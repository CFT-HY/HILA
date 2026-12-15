#include <sstream>
#include <iostream>
#include <string>

#include "toplevelvisitor.h"
#include "hilapp.h"

//////////////////////////////////////////////////////////////////////////////
/// An AST Visitor for checking if a statement (inside site loop)
/// contains a random number generator call.  Goes inside functions as far as it can
//////////////////////////////////////////////////////////////////////////////

// this vector keeps track of FunctionDecls already checked in this search
// - prevents infinite loop in recursion
static std::vector<FunctionDecl *> fdecls;

// functions without visible body called (for the link-time contains_rng check)
static std::vector<FunctionDecl *> bodyless_calls;
static bool collect_bodyless_calls = false;

class containsRandomChecker : public GeneralVisitor,
                              public RecursiveASTVisitor<containsRandomChecker> {

  public:
    bool found_random;

    template <typename visitor_type>
    containsRandomChecker(visitor_type &v) : GeneralVisitor(v) {
        found_random = false;
    }

    // check random number calls
    bool VisitStmt(Stmt *S) {
        if (CallExpr *CE = dyn_cast<CallExpr>(S)) {
            if (FunctionDecl *FD = CE->getDirectCallee()) {
                std::string name = FD->getQualifiedNameAsString();
                if (name == "hila::random") {
                    found_random = true;
                    return false;
                }

                if (has_pragma(FD, pragma_hila::CONTAINS_RNG)) {
                    found_random = true;
                    return false;
                }

                if (!FD->hasBody()) {
                    // defined in another file, RNG use cannot be checked here
                    if (collect_bodyless_calls && is_rng_link_check_candidate(FD))
                        bodyless_calls.push_back(FD);
                } else {
                    // some other function, go in it hierarchially
                    for (auto d : fdecls) {
                        if (d == FD)
                            return true; // was checked, return and continue
                    }
                    // llvm::errs() << "RNG CHECK FUNCTION NAME: " << name << "\n";
                    fdecls.push_back(FD);

                    if (contains_random(FD->getBody())) {
                        // llvm::errs() << "RNG CHECK FUNCTION NAME: " << name << " HAS
                        // RNG INSIDE\n";
                        found_random = true;
                        return false;
                    }
                }
            }
        }
        return true;
    }

    // need to do new "starter pack" here, because the TopLevelVisitor version not
    // callable here
    bool contains_random(Stmt *s) {
        containsRandomChecker chkagain(*this);
        chkagain.TraverseStmt(s);
        return (chkagain.found_random);
    }
};

////////////////////////////////////////////////////////////////////////////////////
/// Check site dependence.  If return status is false, the optional vector
/// dependent_var will contains pointers to variables whose status may change
/// later.  These should be checked if needed.  The vector is unmodified if
/// return is true.
////////////////////////////////////////////////////////////////////////////////////

bool GeneralVisitor::contains_random(Stmt *s, bool collect_link_refs) {

    containsRandomChecker checker(*this);
    fdecls.clear();
    bodyless_calls.clear();
    collect_bodyless_calls = collect_link_refs && !cmdline::no_rng_link_check;

    checker.TraverseStmt(s);

    // If RNG is found, the loop is set up for RNG and calls to other functions are
    // safe.  If not, all functions defined elsewhere must not use RNG - check at link time
    if (collect_bodyless_calls && !checker.found_random) {
        for (FunctionDecl *fd : bodyless_calls)
            state::rng_check_refs.insert(rng_link_check_symbol(fd));
    }

    fdecls.clear();
    bodyless_calls.clear();
    collect_bodyless_calls = false;
    return (checker.found_random);
}
