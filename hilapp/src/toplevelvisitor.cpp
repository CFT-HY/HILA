#include "stringops.h"
#include "hilapp.h"
#include "toplevelvisitor.h"
#include "clang/AST/ParentMapContext.h"
#include "clang/AST/QualTypeNames.h"

#include "idx_expr_evaluator.h"

#include <algorithm>
#include <sstream>
#include <iostream>
#include <string>

/// The class template hila::default_boundary_condition<T>, which gives the default
/// boundary condition of Field<T>.  Its explicit specializations (for user types) must
/// be visible where Field specializations are inserted, like the types themselves.
static ClassTemplateDecl *default_bc_template = nullptr;

/////////
/// Implementation of most toplevelvisitor methods
/////////

#define NEG_DIR_CONST_OFFSET 50

// define the ptr to the visitor here
TopLevelVisitor *g_TopLevelVisitor;

// function used for development
std::string print_TemplatedKind(const enum FunctionDecl::TemplatedKind kind) {
    switch (kind) {
    case FunctionDecl::TemplatedKind::TK_NonTemplate:
        return "TK_NonTemplate";
    case FunctionDecl::TemplatedKind::TK_FunctionTemplate:
        return "TK_FunctionTemplate";
    case FunctionDecl::TemplatedKind::TK_MemberSpecialization:
        return "TK_MemberSpecialization";
    case FunctionDecl::TemplatedKind::TK_FunctionTemplateSpecialization:
        return "TK_FunctionTemplateSpecialization";
    case FunctionDecl::TemplatedKind::TK_DependentFunctionTemplateSpecialization:
        return "TK_DependentFunctionTemplateSpecialization";
    default:
        return "unknown";
    }
}

/// string for the loop call name
static const std::string site_loop_name("onsites");

/// Check the validity a variable reference in a loop
bool FieldRefChecker::VisitDeclRefExpr(DeclRefExpr *e) {
    // It must be declared already. Get the declaration and check
    // the variable list. (If it's not in the list, it's not local)
    // llvm::errs() << "LPC variable reference: " <<  get_stmt_str(e) << "\n" ;
    for (var_info &vi : var_info_list)
        if (vi.is_loop_local && vi.decl == dyn_cast<VarDecl>(e->getDecl())) {
            // It is local! set status
            found_loop_local_var = true;
            vip = &vi;
            break;
        }

    return true;
}

// Walk the tree recursively
bool FieldRefChecker::TraverseStmt(Stmt *s) {
    RecursiveASTVisitor<FieldRefChecker>::TraverseStmt(s);
    return true;
}

// Walk the tree recursively
bool LoopAssignChecker::TraverseStmt(Stmt *s) {
    RecursiveASTVisitor<LoopAssignChecker>::TraverseStmt(s);
    return true;
}

/// Check the validity a variable reference in a loop
bool LoopAssignChecker::VisitDeclRefExpr(DeclRefExpr *e) {
    std::string type = e->getType().getAsString();
    type = remove_extra_whitespace(type);
    if (type.rfind("element<", 0) != std::string::npos) {
        reportDiag(DiagnosticsEngine::Level::Error, e->getSourceRange().getBegin(),
                   "cannot assign a Field element to a non-element type");
    }
    return true;
}

/// Check if an assignment is allowed -- IS THIS NOW SUPERFLUOUS?
// void TopLevelVisitor::check_allowed_assignment(Stmt *s) {
//     if (CXXOperatorCallExpr *OP = dyn_cast<CXXOperatorCallExpr>(s)) {
//         if (OP->getNumArgs() == 2) {
//             // Walk the right hand side to check for element types. None are allowed.
//             std::string type = OP->getArg(0)->getType().getAsString();
//             type = remove_extra_whitespace(type);
//             if (type.rfind("element<", 0) == std::string::npos) {

//                 LoopAssignChecker lac(*this);
//                 lac.TraverseStmt(OP->getArg(1));
//             } else {
//                 // llvm::errs() << " ** Element type : " << type << '\n';
//                 // llvm::errs() << " ** Canonical type without keywords: " <<
//                 // OP->getArg(0)->getType().getCanonicalType().getAsString(PP) <<
//                 '\n';
//             }
//         }
//     }
// }

/// -- Handler utility functions --

//////////////////////////////////////////////////////////////////////////////
/// Go through one field reference within parity loop and store relevant info
/// is_assign: assignment, is_compound: compound assign, is_X: argument is X,
/// is_func_arg: expression is a lvalue-argument (non-const. reference) to function
//////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::handle_field_X_expr(Expr *e, bool &is_assign, bool is_also_read, bool is_X,
                                          bool is_func_arg) {

    e = e->IgnoreParens();
    field_ref lfe;

    e = e->IgnoreImplicit();
    // we know here that Expr is of field-parity type
    if (CXXOperatorCallExpr *OC = dyn_cast<CXXOperatorCallExpr>(e)) {
        lfe.fullExpr = OC;
        // take name
        lfe.nameExpr = OC->getArg(0)->IgnoreImplicit();
        lfe.parityExpr = OC->getArg(1)->IgnoreImplicit();
    } else if (ArraySubscriptExpr *ASE = dyn_cast<ArraySubscriptExpr>(e)) {
        // In template definition TODO: should be removed?  This never happens

        lfe.fullExpr = ASE;
        lfe.nameExpr = ASE->getLHS();
        lfe.parityExpr = ASE->getRHS();
        // llvm::errs() << lfe.fullExpr << " " << lfe.nameExpr << " " << lfe.parityExpr
        // <<
        // "\n";
    } else {
        llvm::errs() << "Should not happen! Error in Field parity\n";
        llvm::errs() << "Expression " << get_stmt_str(e) << '\n';
        exit(1);
    }

    if (is_assign && lfe.nameExpr->getType().isConstQualified()) {
        // llvm::errs() << " ******** CANNOT ASSIGN TO A CONST QUAL VAR, NAME " <<
        // get_stmt_str(lfe.nameExpr) << '\n';
        is_assign = false;
    }

    // Check if the expression is already handled
    for (field_ref r : field_ref_list)
        if (r.fullExpr == lfe.fullExpr) {
            return (true);
        }

    // lfe.nameInd    = writeBuf->markExpr(lfe.nameExpr);
    // lfe.parityInd  = writeBuf->markExpr(lfe.parityExpr);

    lfe.is_written = is_assign;
    lfe.is_read = (is_also_read || !is_assign);
    lfe.sequence = parsing_state.stmt_sequence;

    if (is_assign && (lfe.nameExpr->isModifiableLvalue(*Context) != Expr::MLV_Valid)) {
        reportDiag(DiagnosticsEngine::Level::Error, lfe.nameExpr->getSourceRange().getBegin(),
                   "cannot assign to non-modifiable lvalue Field expression");
    }

    std::string parity_expr_type = get_expr_type(lfe.parityExpr);

    if (parity_expr_type == "Parity") {
        if (is_X) {
            llvm::errs() << "Internal error in handle_loop_parity\n";
            exit(1);
        }
        if (parsing_state.accept_field_parity) {
            // 1st parity statement on a single line lattice loop
            loop_info.parity_expr = lfe.parityExpr;
            loop_info.parity_value = get_parity_val(loop_info.parity_expr);
            loop_info.parity_text = get_stmt_str(loop_info.parity_expr);
        } else {
            reportDiag(DiagnosticsEngine::Level::Error, lfe.parityExpr->getSourceRange().getBegin(),
                       "Field[Parity] not allowed here, use Field[X] -type instead");
        }
    }

    // next ref must have wildcard parity
    parsing_state.accept_field_parity = false;

    if (parity_expr_type == "X_plus_direction" || parity_expr_type == "X_plus_offset") {

        if (is_assign && !is_func_arg) {
            reportDiag(DiagnosticsEngine::Level::Error, lfe.parityExpr->getSourceRange().getBegin(),
                       "assignment to Field expression with [X + dir] -type argument not allowed.");
        }
        if (is_assign && is_func_arg) {
            reportDiag(DiagnosticsEngine::Level::Error, lfe.parityExpr->getSourceRange().getBegin(),
                       "cannot use a non-const. reference to Field expression with [X + "
                       "dir] -type argument.");
        }

        // Now need to split the expr to parity and dir-bits
        // Because of offsets this is pretty complicated to do in AST.
        // We now know that the expr is of type
        // [X+Direction]  or  [X+CoordinateVector] -- just
        // use the textual form of the expression!

        bool has_X;
        lfe.direxpr_s = remove_X(get_stmt_str(lfe.parityExpr), &has_X);

        if (!has_X) {
            reportDiag(DiagnosticsEngine::Level::Fatal, lfe.parityExpr->getSourceRange().getBegin(),
                       "internal error: index should have been X");
            exit(1);
        }

        // llvm::errs() << "Direxpr " << lfe.direxpr_s << '\n';

        lfe.is_direction = true;

        if (parity_expr_type == "X_plus_offset") {

            // It's an offset, no checking here to be done
            lfe.is_offset = true;

            FieldRefChecker frc(*this);
            frc.TraverseStmt(lfe.parityExpr);
            if (frc.isLoopLocal()) {
                reportDiag(DiagnosticsEngine::Level::Error,
                           lfe.parityExpr->getSourceRange().getBegin(),
                           "non-nearest neighbour reference cannot depend on variable "
                           "'%0' defined inside site loop",
                           frc.getLocalVarInfo()->name.c_str());
            } else if (halo_depth() > 1 && !is_assign) {
                // Is it an axis offset X + k*dir which can be read from the deep halo?
                Expr *dirE;
                int k;
                std::vector<Expr *> atoms;
                if (parse_axis_offset(lfe.parityExpr, dirE, k, atoms) && std::abs(k) >= 2 &&
                    std::abs(k) <= halo_depth()) {

                    lfe.is_offset = false;
                    lfe.deep_k = std::abs(k);
                    lfe.deep_dirExpr = dirE;
                    lfe.deep_negate = (k < 0);

                    // register the variables in the direction expression(s), these are
                    // needed in the loop
                    is_assign = false;
                    for (Expr *a : atoms)
                        TraverseStmt(a);
                }
            }

        } else {

            // Now make a check if the reference is just constant (e_x etc.)
            // Need to descend quite deeply into the expr chain
            Expr *e = lfe.parityExpr->IgnoreParens()->IgnoreImplicit();
            CXXOperatorCallExpr *Op = dyn_cast<CXXOperatorCallExpr>(e);
            if (!Op) {
                if (CXXConstructExpr *Ce = dyn_cast<CXXConstructExpr>(e)) {
                    // llvm::errs() << " ---- got Ce, args " << Ce->getNumArgs() <<
                    // '\n';
                    if (Ce->getNumArgs() == 1) {
                        e = Ce->getArg(0)->IgnoreImplicit();
                        Op = dyn_cast<CXXOperatorCallExpr>(e);
                    }
                }
            }

            if (!Op) {
                reportDiag(DiagnosticsEngine::Level::Fatal,
                           lfe.parityExpr->getSourceRange().getBegin(),
                           "internal error: could not parse X + Direction/offset -statement");
                exit(1);
            }

            Expr *dirE = Op->getArg(1)->IgnoreImplicit();
            lfe.dirE = dirE;
            lfe.dir_negate = (strcmp(getOperatorSpelling(Op->getOperator()), "-") == 0);
            if (dirE->isIntegerConstantExpr(*Context)) {
                llvm::APSInt result;

                // Got constant -- interface changes in clang 12 or 13(!)
#if defined(__clang_major__) && (__clang_major__ <= 11)
                dirE->isIntegerConstantExpr(result, *Context);
#elif defined(__clang_major__) && (__clang_major__ <= 15)
                auto res = dirE->getIntegerConstantExpr(*Context);
                result = res.getValue();
#else
                auto res = dirE->getIntegerConstantExpr(*Context);
                result = res.value();
#endif

                // Op must be + or - --get the sign
                const char *ops = getOperatorSpelling(Op->getOperator());

                int offset = 0;
                if (strcmp(ops, "+") == 0)
                    offset = 0;
                else if (strcmp(ops, "-") == 0)
                    offset = NEG_DIR_CONST_OFFSET;
                else {
                    llvm::errs() << "This cannot happen, direction op " << ops << '\n';
                    exit(1);
                }

                lfe.is_constant_direction = true;
                // constant_value is used to uniquely label directions.
                // Give negative dirs an offset of NEG_DIR_CONST_OFFSET=50.
                lfe.constant_value = result.getExtValue() + offset;


                // llvm::errs() << " GOT DIR CONST, value " << lfe.constant_value << "
                // expr " << lfe.direxpr_s << '\n';
            } else {
                lfe.is_constant_direction = false;
                // llvm::errs() << "GOT DIR NOT-CONST " << lfe.direxpr_s << '\n';

                // If the Direction is a variable, add it to the list
                // DeclRefExpr *DRE = dyn_cast<DeclRefExpr>(lfe.dirExpr);
                // static std::string assignop;
                // if(DRE && isa<VarDecl>(DRE->getDecl())) {
                //   handle_var_ref(DRE, false, assignop);
                // }

                // traverse the dir-expression to find var-references etc.
                is_assign = false;
                TraverseStmt(lfe.parityExpr);

                // do it again with fieldrefchecker to see if the dir depends on
                // internal var
                FieldRefChecker frc(*this);
                frc.TraverseStmt(lfe.parityExpr);
                if (frc.isLoopLocal()) {
                    lfe.is_loop_local_dir = true;
                }
            }
        }
    } // end of "Direction"-branch

    // llvm::errs() << "field expr " << get_stmt_str(lfe.nameExpr)
    //              << " Parity " << get_stmt_str(lfe.parityExpr)
    //              << "\n";

    // Check that there are no local variable references up the AST of the name, except in the
    // index of a field selected as base[index], e.g. U[mu][X] inside foralldir(mu). The values
    // the index can have are found after the loop has been traversed,
    // with analyse_loop_local_field_refs()
    FieldRefChecker frc(*this);
    frc.TraverseStmt(lfe.nameExpr);
    if (frc.isLoopLocal()) {

        Expr *base = nullptr;
        Expr *index = nullptr;
        if (auto *OC = dyn_cast<CXXOperatorCallExpr>(lfe.nameExpr);
            OC && OC->getOperator() == OO_Subscript && OC->getNumArgs() == 2) {
            base = OC->getArg(0);
            index = OC->getArg(1);
        } else if (auto *ASE = dyn_cast<ArraySubscriptExpr>(lfe.nameExpr)) {
            base = ASE->getBase();
            index = ASE->getIdx();
        }

        bool base_is_loop_local = false;
        if (base) {
            FieldRefChecker base_frc(*this);
            base_frc.TraverseStmt(base);
            base_is_loop_local = base_frc.isLoopLocal();
        }

        if (base == nullptr || base_is_loop_local ||
            !index->getType()->isIntegralOrEnumerationType()) {
            reportDiag(DiagnosticsEngine::Level::Error, lfe.nameExpr->getSourceRange().getBegin(),
                       "Field reference cannot depend on variable '%0' defined inside "
                       "onsites-loop, except through the index in field[index]",
                       frc.getLocalVarInfo()->name.c_str());
        } else if (lfe.is_written) {
            reportDiag(DiagnosticsEngine::Level::Error, lfe.nameExpr->getSourceRange().getBegin(),
                       "Assignment to a Field selected with an index that depends on variable "
                       "'%0' defined inside onsites-loop is not supported",
                       frc.getLocalVarInfo()->name.c_str());
        } else if (lfe.is_offset) {
            reportDiag(DiagnosticsEngine::Level::Error, lfe.nameExpr->getSourceRange().getBegin(),
                       "Offset reference to a Field selected with an index that depends on "
                       "variable '%0' defined inside onsites-loop is not supported",
                       frc.getLocalVarInfo()->name.c_str());
        } else if (index->HasSideEffects(*Context)) {
            // the index expression is repeated in the generated code, once for each access
            reportDiag(DiagnosticsEngine::Level::Error, index->getSourceRange().getBegin(),
                       "The index of a Field selected with an index that depends on variable "
                       "'%0' defined inside onsites-loop cannot have side effects",
                       frc.getLocalVarInfo()->name.c_str());
        } else if (target.vectorize || target.openacc) {
            // TODO: vectorized and OpenACC targets
            reportDiag(DiagnosticsEngine::Level::Error, lfe.nameExpr->getSourceRange().getBegin(),
                       "Field selected with an index that depends on variable '%0' defined "
                       "inside onsites-loop is supported only with the plain CPU and GPU "
                       "targets",
                       frc.getLocalVarInfo()->name.c_str());
        } else {
            lfe.is_loop_local_ref = true;
            lfe.ref_base = base;
            lfe.ref_index = index;
        }
    }

    if (contains_random(lfe.fullExpr)) {
        reportDiag(DiagnosticsEngine::Level::Error, lfe.fullExpr->getSourceRange().getBegin(),
                   "Field reference cannot call a random number generator");
    }

    field_ref_list.push_back(lfe);

    return (true);
}

//////////////////////////////////////////////////////////////////

///  Utility to find the reduction type

reduction get_reduction_type(bool is_assign, const std::string &assignop, var_info &vi) {
    if (is_assign && (!vi.is_loop_local)) {
        if (assignop == "+=")
            return reduction::SUM;
        if (assignop == "*=")
            return reduction::PRODUCT;
    }
    return reduction::NONE;
}

///////////////////////////////////////////////////////////////////
/// Find the the base of a compound variable expression
/// Going only 1 level down
///////////////////////////////////////////////////////////////////


Expr *TopLevelVisitor::find_base_expr(Expr *E) {


    // RE may be a compound expression. We want the base variable.
    if (DeclRefExpr *DRE = dyn_cast<DeclRefExpr>(E)) {
        return DRE->IgnoreImplicit();
    } else if (ArraySubscriptExpr *ASE = dyn_cast<ArraySubscriptExpr>(E)) {
        return ASE->getBase()->IgnoreImplicit();
    } else if (MemberExpr *ME = dyn_cast<MemberExpr>(E)) {
        return ME->getBase()->IgnoreImplicit();
    } else if (CXXOperatorCallExpr *OCE = dyn_cast<CXXOperatorCallExpr>(E)) {
        if (strcmp(getOperatorSpelling(OCE->getOperator()), "[]") == 0) {
            return OCE->getArg(0)->IgnoreImplicit();
        } else {
            // It's not a variable
            return nullptr;
        }
    } else if (CXXThisExpr *TE = dyn_cast<CXXThisExpr>(E)) {
        return TE;
    }
    return nullptr; // it was something else
}

///////////////////////////////////////////////////////////////////
/// Find the the "root" of a compound var expression, trying
/// to go to the bottom
///////////////////////////////////////////////////////////////////

Expr *TopLevelVisitor::find_root_variable(Expr *E) {
    Expr *RE = E;

    do {
        RE = find_base_expr(RE);
    } while (RE && !dyn_cast<DeclRefExpr>(RE) && !dyn_cast<CXXThisExpr>(RE));
    return RE;
}


///////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::is_variable_loop_local(VarDecl *decl) {
    for (var_decl &d : var_decl_list) {
        if (d.scope >= 0 && decl == d.decl) {
            return true;
        }
    }
    return false;
}

/// handle an array subscript expression.  Operations depend
/// on whether the array is defined loop extern or intern:
///  - if intern, nothing special needs to be done
///  - if extern, check index:
///     - if site dependent, mark loop_info.has_site_dep_cond_or_index
///     - if contains loop local var ref or is site dependent:
///       whole array is input to loop: need to know array size.
///       If size not knowable, flag error
///     - If index is not loop local:
///          -  it is sufficient to read in this array element only,
///             and remove var references to variables in index
///
int TopLevelVisitor::handle_bracket_var_ref(bracket_ref_t &ref, const array_ref::reftype type,
                                            bool &is_assign, std::string &assignop) {

    if (ref.DRE == nullptr) {

        reportDiag(DiagnosticsEngine::Level::Warning, ref.E->getSourceRange().getBegin(),
                   "array brackets '[]' applied to an object hilapp does not know how to handle "
                   "(yet). Assuming object is defined outside of the onsites()-loop.");
    }

    // if this has #pragma direct_access don't do anything
    if (loop_info.has_pragma_access &&
        find_word(loop_info.pragma_access_args, get_stmt_str(ref.DRE)) != std::string::npos) {

        // no need to handle the expression here, bubble up and handle the raw ptr on
        // next visit
        return 0;
    }

    VarDecl *vd = nullptr;
    DeclRefExpr *DRE = dyn_cast<DeclRefExpr>(ref.DRE);
    // if (DRE == nullptr) {
    //     llvm::errs() << "hilapp error: array refs to member variables not yet "
    //                     "implemented - probably does not work\n";
    //     llvm::errs() << "Expression: " << get_stmt_str(ref.E) << '\n';
    //     return 0;
    // }

    if (DRE) {
        vd = dyn_cast<VarDecl>(DRE->getDecl());

        // Check if it's local
        if (is_variable_loop_local(vd)) {
            if (type == array_ref::ARRAY) {

                // if an array is declared within the loop, nothing special needs to
                // be done.  Let us anyway put it through the std handler in order to
                // flag it.

                handle_var_ref(DRE, is_assign, assignop);

                // and traverse whatever is in the index in normal fashion
                is_assign = false; // we're not assigning to the index
                for (auto *s : ref.Idx)
                    TraverseStmt(s);

                parsing_state.skip_children = 1; // it's handled now
                return 1;

            } else if (type == array_ref::STD_ARRAY || type == array_ref::STD_VECTOR) {

                reportDiag(DiagnosticsEngine::Level::Error, ref.E->getSourceRange().getBegin(),
                           "cannot define std::vector or std::array inside onsites()");
                parsing_state.skip_children = 1;
                return 1;

            } else {

                reportDiag(DiagnosticsEngine::Level::Error, ref.E->getSourceRange().getBegin(),
                           "cannot define this type of variable inside onsites()-loop");
                parsing_state.skip_children = 1;
                return 1;
            }
        }
    }

    // Now array is declared outside the loop

    // Base should  not depend on site
    if (is_site_dependent(ref.BASE, &loop_info.conditional_vars)) {
        reportDiag(DiagnosticsEngine::Level::Error, ref.E->getSourceRange().getBegin(),
                   "Base of bracket expression '%0' should be constant within onsites()",
                   get_stmt_str(ref.BASE).c_str());
        parsing_state.skip_children = 1;
        return 1;
    }

    // If index is site dep or contains local variables, we need
    // the whole array in the loop

    bool site_dep = false;
    for (auto *ip : ref.Idx)
        site_dep |= is_site_dependent(ip, &loop_info.conditional_vars);


    // if it is assignment = reduction, don't vectorize
    if (site_dep || is_assign)
        loop_info.has_site_dependent_cond_or_index = true;

    reduction reduction_type;
    if (is_assign) {
        if (assignop == "+=")
            reduction_type = reduction::SUM;
        else
            reduction_type = reduction::PRODUCT;

    } else {
        reduction_type = reduction::NONE;
    }

    // has this array been referred to already?
    // if so, mark and return
    for (array_ref &ar : array_ref_list) {
        bool check = false;

        // if the BASE is var ref, check the declaration
        if (ref.DRE == ref.BASE) {
            if (vd == ar.vd && ar.type != array_ref::REPLACE)
                check = true;
        } else {
            // otherwise check the ref name
            if (!check && ar.name == get_stmt_str(ref.BASE))
                check = true;
        }

        if (check) {

            if ((ar.type == array_ref::REDUCTION) ^ (type == array_ref::REDUCTION)) {
                reportDiag(DiagnosticsEngine::Level::Error, ref.E->getSourceRange().getBegin(),
                           "ReductionVector cannot be used on RHS and LHS simultaneously.");
                parsing_state.skip_children = 1;
                return 1;
            }

            if (ar.type == array_ref::REDUCTION && ar.reduction_type != reduction_type) {
                reportDiag(DiagnosticsEngine::Level::Error, ref.E->getSourceRange().getBegin(),
                           "cannot use '+=' and '*=' reduction to the same variable "
                           "simultaneously.");
                parsing_state.skip_children = 1;
                return 1;
            }

            ar.refs.push_back(ref);
            is_assign = false; // reset assign for index traversal
            for (auto *ip : ref.Idx)
                TraverseStmt(ip); // need to traverse index normally
            parsing_state.skip_children = 1;
            return 1;
        }
    }


    // now it is a new array ref
    array_ref ar;
    ar.refs.push_back(ref);
    ar.vd = vd;
    if (vd && ref.DRE == ref.BASE) {
        ar.name = vd->getNameAsString();
    } else {
        ar.name = get_stmt_str(ref.BASE);
    }

    // get type of the element of the array
    ar.element_type = ref.E->getType().getCanonicalType().getAsString(PP);

    // and save the type of reduction
    ar.reduction_type = reduction_type;

    bool has_loop_local_var = false;
    for (auto *ip : ref.Idx) {

        has_loop_local_var |= contains_loop_local_var(ip, nullptr);
    }

    // let the refs to ReductionVectors be handled further down
    if (!site_dep && !has_loop_local_var && type != array_ref::REDUCTION) {

        // now it is a fixed index - move whole arr ref outside the loop
        // Note: multiple refrences are not checked, thus, same element can be
        // referred more than once.  TODO? (small optimization)
        // instead of array_ref_list use here loop_const_expr_ref

        handle_loop_const_expr_ref(ref.E, is_assign, assignop);

        parsing_state.skip_children = 1; // no need to look inside the replacement

        // currently is_assign == false here alwasy
        // if (!is_assign) {
        //     ar.type = array_ref::REPLACE;
        //     array_ref_list.push_back(ar);

        //     parsing_state.skip_children = 1; // no need to look inside the replacement
        // }

        return 1;
    }

    // Cannot assign to an non-vector reduction array, vector etc. if there are site
    // dependent indices or other bits

    if (is_assign && (site_dep || has_loop_local_var) && type != array_ref::REDUCTION) {
        reportDiag(DiagnosticsEngine::Level::Error, ref.E->getSourceRange().getBegin(),
                   "cannot assign to an array, std::vector or std::array where the access depends"
                   " on a variable which may be changed inside loop execution. Use "
                   "ReductionVector if this behaviour is needed.");
        return 1;
    }


    // Now there is site dep/loop local stuff in index.  Whole array has to be taken
    // "in".

    ar.type = type;

    if (type == array_ref::ARRAY) {
        const ConstantArrayType *cat = Context->getAsConstantArrayType(ref.BASE->getType());
        if (cat) {

            ar.size = 1;
            ar.dimensions.clear();

            do {
                size_t d = cat->getSize().getZExtValue(); // get (extended) size value
                ar.dimensions.push_back(d);
                ar.size *= d;
                cat = Context->getAsConstantArrayType(cat->getElementType());
            } while (cat);


            ar.size_expr = std::to_string(ar.size);
            ar.data_ptr = ar.name;

            // llvm::errs() << " %%% Found constant array type expr, size ";
            // for (auto d : ar.dimensions)
            //     llvm::errs() << '[' << d << ']';
            // llvm::errs() << "\n";

        } else {
            // Do not accept arrays with variable size!  The size expression does not
            // nacessarily evaluate correctly due to problems with C(++) arrays
            // (TODO: use pragma?)
            //
            // const VariableArrayType *vat =
            // Context->getAsVariableArrayType(vd->getType()); if (vat) {
            //     llvm::errs() << " %%% Found variable array type expr, size "
            //                  << get_stmt_str(vat->getSizeExpr()) << "\n";

            //     ar.size = 0;
            //     ar.size_expr = vat->getSizeExpr();

            // } else {

            // Now different array type - flag as error
            reportDiag(DiagnosticsEngine::Level::Error, ref.E->getSourceRange().getBegin(),
                       "array size is unknown - recommend using Vector<>, "
                       "std::array<> or std::vector<> instead");

            parsing_state.skip_children = 1;
            return 1;
        }
    } else {

        std::string typestr = ref.BASE->getType().getCanonicalType().getAsString(PP);

        if (type == array_ref::STD_ARRAY) {

            // find the last arg in template

            int i = typestr.rfind('>');
            int j = typestr.rfind(',', i);
            ar.size = std::stoi(typestr.substr(j + 1, i - j - 1));
            ar.size_expr = std::to_string(ar.size);
            ar.data_ptr = ar.name + ".data()";

        } else {

            // Now it must be std::vector<> or ReductionVector.  Size is dynamic

            ar.size = 0;
            ar.size_expr = ar.name + ".size()";
            ar.data_ptr = ar.name + ".data()";

            if (type == array_ref::REDUCTION)
                ar.reduction_type = reduction_type;
        }
    }

    array_ref_list.push_back(ar);

    // traverse whatever is in the index in normal fashion
    is_assign = false; // not assign to index
    for (auto *ip : ref.Idx)
        TraverseStmt(ip);

    parsing_state.skip_children = 1;
    return 1;
}

///////////////////////////////////////////////////////////////////////////////

int TopLevelVisitor::handle_array_var_ref(ArraySubscriptExpr *ASE, bool &is_assign,
                                          std::string &assignop) {

    bracket_ref_t br;
    br.E = ASE;
    br.BASE = find_base_expr(ASE);
    br.DRE = find_root_variable(ASE);
    br.Idx.push_back(ASE->getIdx());
    while ((ASE = dyn_cast<ArraySubscriptExpr>(ASE->getLHS()->IgnoreImplicit()))) {
        br.Idx.push_back(ASE->getIdx());
    }
    return handle_bracket_var_ref(br, array_ref::ARRAY, is_assign, assignop);
}

///////////////////////////////////////////////////////////////////////////////
/// is_vector_reference() true if expression is of type var[], where
/// var is std::vector<> or std::array<>
///////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::is_vector_reference(Stmt *s) {
    Expr *E = dyn_cast<Expr>(s);
    if (E) {
        E = E->IgnoreParens();
        CXXOperatorCallExpr *OC = dyn_cast<CXXOperatorCallExpr>(E);
        if (OC && strcmp(getOperatorSpelling(OC->getOperator()), "[]") == 0) {

            // Arg(1) is the "root"
            std::string type = OC->getArg(0)->getType().getCanonicalType().getAsString(PP);

            if (type.find("std::vector<") == 0 || type.find("std::array<") == 0 ||
                type.find("ReductionVector") == 0)
                return true;
        }
    }
    return false;
}

///////////////////////////////////////////////////////////////////////////////
/// handle_vector_reference() processes references like v[index], where
/// v is std::vector, std::array or ReductionVector. Called only if is_vector_reference() is true
///////////////////////////////////////////////////////////////////////////////
bool TopLevelVisitor::handle_vector_reference(Stmt *s, bool &is_assign, std::string &assignop,
                                              Stmt *assign_stmt) {

    bracket_ref_t br;

    br.E = dyn_cast<Expr>(s);
    CXXOperatorCallExpr *OC = dyn_cast<CXXOperatorCallExpr>(br.E);

    br.BASE = find_base_expr(br.E);
    br.DRE = find_root_variable(br.E);

    br.Idx.push_back(OC->getArg(1)->IgnoreImplicit());

    if (is_assign)
        br.assign_stmt = assign_stmt;

    std::string type = OC->getArg(0)->getType().getCanonicalType().getAsString(PP);

    array_ref::reftype rt;
    if (type.find("std::vector<") == 0)
        rt = array_ref::STD_VECTOR;
    else if (type.find("std::array<") == 0)
        rt = array_ref::STD_ARRAY;
    else {
        // now we know it is ReductionVector.  Treat is as reduction only if it is
        // assignment
        if (is_assign)
            rt = array_ref::REDUCTION;
        else
            rt = array_ref::STD_ARRAY;
    }

    handle_bracket_var_ref(br, rt, is_assign, assignop);

    return true;
}

///////////////////////////////////////////////////////////////////////////////
/// is_select_stmt() true if expression is of type a.select()
///
///////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::is_select_stmt(Stmt *s, Expr **value_expr) {

    CXXMemberCallExpr *MCE = dyn_cast<CXXMemberCallExpr>(s);

    if (!MCE)
        return false;

    bool is_value;

    std::string type = MCE->getType().getCanonicalType().getAsString(PP);
    if (type.find("site_select_type_") == 0) {
        is_value = false;
    } else if (type.find("site_value_select_type_") == 0) {
        is_value = true;
    } else
        return false;

    selection_info sel;
    sel.MCE = MCE;

    Expr *E = MCE->getImplicitObjectArgument();
    // DeclRefExpr *DRE = dyn_cast<DeclRefExpr>(E);
    if (E) {

        if (!is_loop_constant(E)) {
            reportDiag(DiagnosticsEngine::Level::Error, E->getSourceRange().getBegin(),
                       "Selection variable expression must be loop constant");
            return false;
        }

        sel.ref = E;
        sel.new_name = "HILA_" + clean_name(get_stmt_str(E));

        sel.previous_selection = nullptr;
        for (auto &s : selection_info_list) {
            if (is_duplicate_expr(E, s.ref)) {
                sel.previous_selection = &s;
                break;
            }
        }

        sel.assign_expr = nullptr;

        // was it SiteValueSelect?
        if (is_value) {
            sel.assign_expr = MCE->getArg(1);

            std::string t = E->getType().getCanonicalType().getAsString(PP);

            // HACK: extract type from between < >
            auto a = t.find_first_of('<');
            auto b = t.find_last_of('>');
            if (a >= b || b == std::string::npos) {
                reportDiag(
                    DiagnosticsEngine::Level::Error, E->getSourceRange().getBegin(),
                    "hilapp internal error in deducing the type of the SiteValueSelect variable");
            }

            sel.val_type = t.substr(a + 1, b - a - 1);
            // llvm::errs() << sel.val_type << '\n';
        }

        *value_expr = sel.assign_expr;

        selection_info_list.push_back(sel);
    }

    return true;
}

///////////////////////////////////////////////////////////////////////////////
///  Handle constant expressions referred to in loops
///  Const reference is left as is, EXCEPT if:
///   - target is kernelized
///   - const is defined outside loop body
///  If this is true, const ref is substituted with the const value
///  This may cause problems if types are different: e.g. const is enum value,
///  and it is substituted with an int literal.  Try to help with type casting!
///////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::handle_constant_ref(Expr *E) {

    APValue val;
    if (!E->isCXX11ConstantExpr(HILAPP_ARGS_isCXX11ConstantExpr(*Context, &val, nullptr)))
        return false; // nothing

    // no need to do anything if not kernelized
    if (!target.kernelize)
        return true;

    E = E->IgnoreImplicit();
    // If it is not a declrefexpr it is probably a literal number.
    // Continue to next node in ast
    DeclRefExpr *DRE = dyn_cast<DeclRefExpr>(E);
    if (DRE == nullptr)
        return true;

    // what is the type of the const?
    QualType ty = DRE->getType().getCanonicalType();
    const Type *typtr = ty.getTypePtr();

    // llvm::errs() << "GOT CONST, type " << ty.getAsString() << "  expr " <<
    // get_stmt_str(E)
    //              << "  VALUEKIND " << val.getKind() << '\n';

    // leave enums as they are -- assume that defined elsewhere!
    if (typtr->isEnumeralType())
        return true;


    if (typtr->isIntegerType()) {
        // replace ints by numbers - don't trust APValue val above, there seems to be a
        // bug

        llvm::APSInt result;
#if defined(__clang_major__) && (__clang_major__ <= 11)
        DRE->isIntegerConstantExpr(result, *Context);
#elif defined(__clang_major__) && (__clang_major__ <= 15)
        auto res = DRE->getIntegerConstantExpr(*Context);
        result = res.getValue();
#else
        auto res = DRE->getIntegerConstantExpr(*Context);
        result = res.value();
#endif

        // Value is fine
        // (unsigned values above INT64_MAX, e.g. ~uint64_t(0), do not fit getExtValue())
        std::string value;
        if (result.isUnsigned() && result.getActiveBits() > 63)
            value = std::to_string(result.getZExtValue()) + "ULL";
        else
            value = std::to_string(result.getExtValue());
        writeBuf->replace(DRE->getSourceRange(), value);

        // llvm::errs() << "   INT CONST VALUE IS " << value << '\n';


    } else if (typtr->isFloatingType()) {
        char buf[200];
        std::snprintf(buf, 199, "%.18g", val.getFloat().convertToDouble());
        writeBuf->replace(DRE->getSourceRange(), buf);

        // llvm::errs() << "   FLOAT CONST VALUE " << buf << '\n';
    } else {
        // don't know now what it is, hoping for the best
        return true;
    }

    parsing_state.skip_children = 1;
    return true;
}

///////////////////////////////////////////////////////////////////////////////
/// handle_constant_expr_ref handles (non-variable) expressions which are site
/// loop constants.  This includes struct/class members (and array refs?)
///////////////////////////////////////////////////////////////////////////////

void TopLevelVisitor::handle_loop_const_expr_ref(Expr *E, bool is_assign, std::string assignop) {

    // First, get the string rep of the expression
    std::string expression = get_stmt_str(E);
    std::string expstr = remove_all_whitespace(expression);

    if (is_assign && assignop != "+=") {
        reportDiag(DiagnosticsEngine::Level::Error, E->getSourceRange().getBegin(),
                   "expression can be used only on the lhs of a sum reduction (+=)");
        return;
    }

    // Did we already have it?
    for (loop_const_expr_ref &cer : loop_const_expr_ref_list) {
        if (cer.exprstring == expstr) {
            if ((is_assign && cer.reduction_type == reduction::NONE) ||
                !is_assign && cer.reduction_type != reduction::NONE) {

                reportDiag(DiagnosticsEngine::Level::Error, E->getSourceRange().getBegin(),
                           "expression cannot be used in reduction and on RHS of statement in the "
                           "same loop");

                reportDiag(DiagnosticsEngine::Level::Note, cer.refs[0]->getSourceRange().getBegin(),
                           "location of another reference");
                return;
            }

            cer.refs.push_back(E);
            return;
        }
    }

    // New ref
    loop_const_expr_ref eref;

    eref.refs.push_back(E);
    eref.expression = expression;
    eref.exprstring = expstr;

    // Get the type of the expr
    clang::QualType typ =
        E->getType().getUnqualifiedType().getCanonicalType().getNonReferenceType();
    typ.removeLocalConst();
    eref.type = typ.getAsString(PP);

    if (is_assign)
        eref.reduction_type = reduction::SUM;
    else
        eref.reduction_type = reduction::NONE;

    loop_const_expr_ref_list.push_back(eref);
}

///////////////////////////////////////////////////////////////////////////////
/// handle_full_loop_stmt() is the starting point for the analysis of all
/// "parity" -loops
///////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::handle_full_loop_stmt(Stmt *ls, bool field_parity_ok) {
    // init edit buffer
    // Buf.create( &TheRewriter, ls );

    field_ref_list.clear();
    special_function_call_list.clear();
    var_info_list.clear();
    var_decl_list.clear();
    array_ref_list.clear();
    loop_const_expr_ref_list.clear();
    loop_function_calls.clear();
    selection_info_list.clear();
    field_function_call_list.clear();

    global.location.loop = ls->getSourceRange().getBegin();
    loop_info.clear_except_external();
    loop_info.range = ls->getSourceRange();
    parsing_state.accept_field_parity = field_parity_ok;

    // the following is for taking the parity from next elem
    parsing_state.scope_level = 0;
    parsing_state.in_loop_body = true;
    parsing_state.current_loop_body = ls;
    parsing_state.ast_depth = 0; // renormalize to the beginning of loop
    parsing_state.stmt_sequence = 0;

    // code analysis starts here
    TraverseStmt(ls);

    parsing_state.in_loop_body = false;
    parsing_state.current_loop_body = nullptr;
    parsing_state.ast_depth = 0;

    // check and analyze the field expressions
    check_var_info_list();
    check_addrofops_and_refs(ls); // scan through the full loop again
    analyse_loop_local_field_refs(ls);
    check_field_ref_list();
    process_loop_functions(); // revisit functions when vars are fully resolved

    // if no RNG is found, functions called here but defined in other files are checked at
    // link time not to use RNG (if they do, their declarations must have contains_rng)
    if (!loop_info.contains_random)
        loop_info.contains_random = contains_random(ls, true);

    // check here also if conditionals are site dependent through var dependence
    // because var_info_list was checked above, once is enough
    if (loop_info.has_site_dependent_cond_or_index == false) {
        for (auto *n : loop_info.conditional_vars)
            if (n->is_site_dependent)
                loop_info.has_site_dependent_cond_or_index = true;
    }

    // if (loop_info.has_site_dependent_conditional) llvm::errs() << "Cond is site
    // dep!\n";

    // and now generate the appropriate code

    generate_code(ls);

    // Buf.clear();

    // Emit the original command as a commented line
    writeBuf->insert(get_real_range(ls->getSourceRange()).getBegin(),
                     comment_string(global.full_loop_text) + "\n", true, true);

    global.full_loop_text = "";

    // don't go again through the arguments
    parsing_state.skip_children = 1;

    return true;
}

////////////////////////////////////////////////////////////////////////////////
///  MAIN LOOP BODY STATEMENT ANALYSIS HAPPENS HERE
///  act on statements within the parity loops.  This is called
///  from VisitStmt() if the status state::in_loop_body is true
////////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::is_assignment_value_unused(Stmt *s) {

    if (s->getBeginLoc().isMacroID() || s->getEndLoc().isMacroID())
        return false;

    // go up through possible ExprWithCleanups
    const Stmt *cur = s;
    while (true) {
        auto parents = Context->getParents(*cur);
        if (parents.size() != 1)
            return false;
        if (const ExprWithCleanups *EWC = parents[0].get<ExprWithCleanups>()) {
            cur = EWC;
            continue;
        }
        const Stmt *P = parents[0].get<Stmt>();
        if (P == nullptr)
            return false;
        if (isa<CompoundStmt>(P))
            return true;
        if (const IfStmt *IS = dyn_cast<IfStmt>(P))
            return cur == IS->getThen() || cur == IS->getElse();
        if (const ForStmt *FS = dyn_cast<ForStmt>(P))
            return cur == FS->getBody() || cur == FS->getInc();
        if (const WhileStmt *WS = dyn_cast<WhileStmt>(P))
            return cur == WS->getBody();
        if (const DoStmt *DS = dyn_cast<DoStmt>(P))
            return cur == DS->getBody();
        if (const CXXForRangeStmt *RS = dyn_cast<CXXForRangeStmt>(P))
            return cur == RS->getBody();
        if (const SwitchCase *SC = dyn_cast<SwitchCase>(P))
            return cur == SC->getSubStmt();
        return false;
    }
}

bool TopLevelVisitor::handle_loop_body_stmt(Stmt *s) {

    // This keeps track of the assignment to field
    // must remember the set value across calls
    static bool is_assignment = false;
    static bool is_compound = false;
    static Stmt *assign_stmt = nullptr;
    static std::string assignop;
    static bool is_field_assign = false;

    // depth = 1 is the "top level" statement, should give fully formed
    // c++ statements separated by ';'.  These act as sequencing points
    // This is used to obtain assignment and read ordering
    if (parsing_state.ast_depth == 1)
        parsing_state.stmt_sequence++;

    // Need to recognize assignments lf[X] =  or lf[X] += etc.
    // And also assignments to other vars: t += norm2(lf[X]) etc.
    Expr *assignee, *assigned_expr;
    if (is_assignment_expr(s, &assignop, is_compound, &assignee, &assigned_expr)) {

        // check_allowed_assignment(s);
        assign_stmt = s;
        is_assignment = true;

        // Need to mark/handle the assignment method if necessary
        // Note that the args are not handled here, just the function call
        if (is_constructor_stmt(s)) {
            handle_constructor_in_loop(s);
        } else if (is_function_call_stmt(s)) {
            handle_function_call_in_loop(s);
        }

        // Check type, if it is f[X] or f[parity] - then we do not (necessarily)
        // need to read in the variable
        is_field_assign = (is_field_parity_expr(assignee) || is_field_with_X_expr(assignee));

        // llvm::errs() << "ASSIGNMENT EXPR " << get_stmt_str(s) << '\n';
        // llvm::errs() << "  ASSIGNEE " << get_stmt_str(assignee) << '\n';
        // llvm::errs() << "  ASSIGNED " << get_stmt_str(assigned_expr) << '\n';

        if (!is_field_assign && is_compound && is_simple_reduction(assignop, assignee)) {
            // collect here
        }

        TraverseStmt(assignee);
        is_assignment = false;

        // Mark plain f[X] = ... -assignments, these can be written directly to the field
        if (is_field_assign && !is_compound && !field_ref_list.empty() &&
            field_ref_list.back().fullExpr == assignee->IgnoreParens()->IgnoreImplicit() &&
            is_assignment_value_unused(s)) {
            field_ref_list.back().assignExpr = cast<Expr>(s);
        }

        TraverseStmt(assigned_expr);
        parsing_state.skip_children = 1;

        return true;
    }

    // what about ++ or --?
    if (is_increment_expr(s, &assignee)) {

        is_assignment = true;
        is_compound = true;
        assign_stmt = nullptr;
        assignop = "++"; // generic flag for all inc/dec operators

        is_field_assign = (is_field_parity_expr(assignee) || is_field_with_X_expr(assignee));

        TraverseStmt(assignee);

        is_assignment = false;
        parsing_state.skip_children = 1;

        return true;
    }

    // if (isa<MemberExpr>(s)) {
    //     if (is_assignment) is_member_expr = true;
    // }

    // Site selection operations -
    Expr *select_assign = nullptr;
    if (is_select_stmt(s, &select_assign)) {
        if (select_assign)
            TraverseStmt(select_assign);

        parsing_state.skip_children = 1;
        return true;
    }

    if (is_constructor_stmt(s)) {
        handle_constructor_in_loop(s);
        // return true;
    }

    // Check for std::vector or std::array references
    if (is_vector_reference(s)) {
        handle_vector_reference(s, is_assignment, assignop, assign_stmt);
        parsing_state.skip_children = 1;
        is_assignment = false;
        return true;
    }

    // Check c++ methods  -- HMM: it seems above function call stmt catches these first
    if (0 && is_member_call_stmt(s)) {
        handle_member_call_in_loop(s);
        // let this fall trough, for now ...
        // return true;
    }

    // Check for function calls parameters. We need to determine if the
    // function can assign to the a field parameter (is not const).
    // field functions access fields - handle these separately, see field_function.cpp
    if (CallExpr *CE = dyn_cast<CallExpr>(s)) {
        if (handle_field_function_call(CE)) {
            parsing_state.skip_children = 1;
            is_assignment = false;
            return true;
        }
    }

    if (is_function_call_stmt(s)) {

        // remove loop const functions from loop body
        // TAKE THIS AWAY FOR NOW - IF LOOP CONST FUNCTION DEPENDS ON TEMPLATE PARAMETERS
        // THINGS CAN GO WRONG!
        // if (!is_assignment && loop_constant_function_call(s)) {
        //     parsing_state.skip_children = 1;
        //     return true;
        // }

        handle_function_call_in_loop(s, is_assignment);
        // let this fall trough, for - expr f[X] is a function call and is trapped
        // below too
        // is_assignment = false;
        // parsing_state.skip_children = 1;
        // return true;
    }

    // if (is_user_cast_stmt(s)) {
    //     // llvm::errs() << "GOT USER CAST " << get_stmt_str(s) << '\n';
    // }

    // catch then expressions
    if (Expr *E = dyn_cast<Expr>(s)) {

        // Avoid treating constexprs as variables
        if (handle_constant_ref(E)) {
            return true;
        }

        // if (UnaryOperator *U = dyn_cast<UnaryOperator>(E)) {
        //     if ()
        // }

        // if (is_field_element_expr(E)) {
        // run this expr type up until we find field variable refs
        if (is_field_with_X_expr(E)) {
            // It is Field[X] reference
            // get the expression for field name
            handle_field_X_expr(E, is_assignment, is_compound || !is_field_assign, true);

            parsing_state.skip_children = 1;
            is_assignment = false;
            return true;
        }

        if (is_field_parity_expr(E)) {
            // Now we know it is a field parity reference
            // get the expression for field name

            handle_field_X_expr(E, is_assignment, is_compound || !is_field_assign, false);

            is_assignment = false;
            parsing_state.skip_children = 1;
            return true;
        }

        if (is_field_expr(E)) {
            // field without [X], bad usually (TODO: allow  scalar func(field)-type?)
            reportDiag(DiagnosticsEngine::Level::Error, E->getSourceRange().getBegin(),
                       "Field expressions without [X] not allowed within site loop");
            parsing_state.skip_children = 1; // once is enough
            return true;
        }

        // check in general array-type access ops - may prevent vectorization
        // if index is site dependent
        if (is_site_dependent_access_op(E)) {
            loop_info.has_site_dependent_cond_or_index = true;
        }

        // if (UnaryOperator * UO = dyn_cast<UnaryOperator>(E)) {
        //   if (UO->getOpcode() == UnaryOperatorKind::UO_AddrOf &&
        //       does_expr_contain_field( UO->getSubExpr() ) ) {
        //     reportDiag(DiagnosticsEngine::Level::Error,
        //                E->getSourceRange().getBegin(),
        //                "Taking address of '%0' is not allowed, suggest using
        //                references. " "If a pointer is necessary, copy first: 'auto v
        //                = %1; auto *p = &v;'", get_stmt_str(UO->getSubExpr()).c_str(),
        //                get_stmt_str(UO->getSubExpr()).c_str() );

        //     parsing_state.skip_children = 1;  // once is enough
        //     return true;
        //   }
        // }

        if (DeclRefExpr *DRE = dyn_cast<DeclRefExpr>(E)) {
            if (isa<VarDecl>(DRE->getDecl())) {
                // now it should be var ref non-field

                // hila loop global var check
                if (handle_global_var_ref(DRE)) {
                    parsing_state.skip_children = 1;
                    is_assignment = false;
                    return true;
                }

                // check if it is raw ptr access, mark if so
                bool raw = (loop_info.has_pragma_access &&
                            find_word(loop_info.pragma_access_args,
                                      DRE->getDecl()->getNameAsString()) != std::string::npos);

                handle_var_ref(DRE, is_assignment, assignop, assign_stmt, raw);


                // llvm::errs() << "Variable ref: " << get_stmt_str(E) << " Assign " <<
                // is_assignment << '\n';

                parsing_state.skip_children = 1;
                is_assignment = false;
                return true;
            }
            // TODO: function ref?
        }

        if (MemberExpr *ME = dyn_cast<MemberExpr>(E)) {

            // nothing to do if not loop const (PROBABLY?)
            // Check also the type: if it is not trivial, don't know what to do here
            if (!is_assignment && is_loop_constant(E) && ME->getType().isTrivialType(*Context)) {

                handle_loop_const_expr_ref(E, is_assignment, assignop);

                parsing_state.skip_children = 1;
                return true;
            }
        }

        if (isa<ArraySubscriptExpr>(E)) {
            // llvm::errs() << "  It's array expr "
            //              << TheRewriter.getRewrittenText(E->getSourceRange()) <<
            //              "\n";

            // If there's a field ref in base subscript return, let us handle it separately. Note:
            // assign should remain valid (if exists)
            if (contains_field_ref(find_base_expr(E))) {
                return true;
            }

            auto a = dyn_cast<ArraySubscriptExpr>(E);

            // At this point this should be an allowed expression?
            // llvm::errs() << " ARRAY EXPRS " << get_stmt_str(E) << '\n';
            int is_handled = handle_array_var_ref(a, is_assignment, assignop);

            // We don't want to handle the array variable or the index separately
            parsing_state.skip_children = is_handled;
            is_assignment = false;
            return true;
        }

    } // Expr checking branch - now others...

    // This reached only if s is not Expr

    if (handle_constexpr_if(s)) {
        parsing_state.skip_children = 1;
        return true;
    }


    // start {...} -block or other compound
    if (isa<CompoundStmt>(s) || isa<ForStmt>(s) || isa<IfStmt>(s) || isa<WhileStmt>(s) ||
        isa<DoStmt>(s) || isa<SwitchStmt>(s) || isa<ConditionalOperator>(s)) {

        if (is_onsites(s)) {
            reportDiag(DiagnosticsEngine::Level::Error, s->getSourceRange().getBegin(),
                       "nested '%0'-loops are not allowed", site_loop_name.c_str());
            parsing_state.skip_children = 1; // once is enough
            return true;
        }

        static bool passthrough = false;
        // traverse each stmt - use passthrough trick if needed
        if (passthrough) {
            passthrough = false;
            return true;
        }

        parsing_state.scope_level++;
        passthrough = true; // next visit will be to the same node, skip

        // Reset ast_depth, so that depth == 0 again for the block.
        if (isa<CompoundStmt>(s))
            parsing_state.ast_depth = -1;

        TraverseStmt(s);

        // check also the conditionals - are these site dependent?
        Expr *condexpr = nullptr;
        if (IfStmt *IS = dyn_cast<IfStmt>(s))
            condexpr = IS->getCond();
        else if (ForStmt *FS = dyn_cast<ForStmt>(s))
            condexpr = FS->getCond();
        else if (WhileStmt *WS = dyn_cast<WhileStmt>(s))
            condexpr = WS->getCond();
        else if (DoStmt *DS = dyn_cast<DoStmt>(s))
            condexpr = DS->getCond();
        else if (SwitchStmt *SS = dyn_cast<SwitchStmt>(s))
            condexpr = SS->getCond();
        else if (ConditionalOperator *CO = dyn_cast<ConditionalOperator>(s))
            condexpr = CO->getCond();

        if (condexpr != nullptr) {
            if (!loop_info.has_site_dependent_cond_or_index) {
                loop_info.has_site_dependent_cond_or_index =
                    is_site_dependent(condexpr, &loop_info.conditional_vars);
                if (loop_info.has_site_dependent_cond_or_index)
                    loop_info.condExpr = condexpr;
            }

            // Flag general cond expression.  This must be done even if site dependence
            // was already found (eg. site dependent array index in the loop body),
            // otherwise conditionally assigned fields are not read in first
            loop_info.has_conditional = true;
        }

        parsing_state.ast_depth = 0;

        parsing_state.scope_level--;
        remove_vars_out_of_scope(parsing_state.scope_level);
        parsing_state.skip_children = 1;
        return true;
    }

    return true;
}

////////////////////////////////////////////////////////////////////////////
///  Handle if constexpr () -statements
///  Comment out the non-selected branch completely, otherwise
///  can cause problems because it is not traversed in templates
///
////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::handle_constexpr_if(Stmt *s) {

    IfStmt *ifstmt = dyn_cast<IfStmt>(s);
    if (!(ifstmt && ifstmt->isConstexpr()))
        return false;

    auto nondiscarded = ifstmt->getNondiscardedCase(*Context);
    if (!nondiscarded.has_value())
        return false;

    // llvm::errs() << "Got if constexpr()\n";
    Stmt *st = nullptr;

    if (ifstmt->getInit())
        TraverseStmt(ifstmt->getInit());

    if (ifstmt->getCond())
        TraverseStmt(ifstmt->getCond());

    if (ifstmt->getThen() == nondiscarded.value()) {
        TraverseStmt(ifstmt->getThen());
        if (ifstmt->getElse()) {
            st = ifstmt->getElse();
            // llvm::errs() << " REMOVE ELSE\n";
        }
    } else if (nondiscarded.value() == nullptr || ifstmt->getElse() == nondiscarded.value()) {
        st = ifstmt->getThen();
        // llvm::errs() << " REMOVE THEN\n";
        if (ifstmt->getElse()) {
            TraverseStmt(ifstmt->getElse());
        }
    }

    if (st != nullptr) {
        SourceRange r = getRangeWithSemicolon(st->getSourceRange(), false);
        writeBuf->insert(r.getBegin(), "{}\n#if 0  // hilapp commented out\n", true, false);
        writeBuf->insert_after(getSourceLocationAtEndOfRange(r), "\n#endif // end commented out\n",
                               true, false);
    }

    // if (ifstmt->getInit())
    //     llvm::errs() << " INIT: " << get_stmt_str(ifstmt->getInit()) << '\n';
    // if (ifstmt->getCond())
    //     llvm::errs() << " COND: " << get_stmt_str(ifstmt->getCond()) << '\n';
    // if (ifstmt->getThen())
    //     llvm::errs() << " THEN: " << get_stmt_str(ifstmt->getThen()) << '\n';
    // if (ifstmt->getElse())
    //     llvm::errs() << " ELSE: " << get_stmt_str(ifstmt->getElse()) << '\n';

    return true;
}


////////////////////////////////////////////////////////////////////////////
///  List Field<> specializations
///  This does not currently do anything necessary, specializations are
///  now handled as Field<> are used in loops
///
////////////////////////////////////////////////////////////////////////////

int TopLevelVisitor::handle_field_specializations(ClassTemplateDecl *D) {
    // save global, perhaps needed (perhaps not)
    field_decl = D;

    if (cmdline::verbosity >= 2)
        llvm::errs() << "Field<type> specializations in this compilation unit:\n";

    int count = 0;
    for (auto spec = D->spec_begin(); spec != D->spec_end(); spec++) {
        count++;
        auto &args = spec->getTemplateArgs();

        // Field<T, BC>: element type T and boundary condition type BC
        if (args.size() < 1 || args.size() > 2) {
            llvm::errs() << " *** Fatal: Field<> should have 1 or 2 template arguments\n";
            exit(1);
        }
        if (TemplateArgument::ArgKind::Type != args.get(0).getKind()) {
            reportDiag(DiagnosticsEngine::Level::Error, D->getSourceRange().getBegin(),
                       "expecting type argument in \'Field\' template");
            return (0);
        }

        // Get typename without class, struct... qualifiers
        std::string typestr = args.get(0).getAsType().getAsString(PP);

        if (cmdline::verbosity >= 2) {
            llvm::errs() << "  Field < " << typestr << " >";
            if (spec->isExplicitSpecialization())
                llvm::errs() << " explicit specialization\n";
            else
                llvm::errs() << '\n';
        }
    }
    return (count);

} // end of "field"

////////////////////////////////////////////////////////////////////////////////////
/// These are the main traverse methods
/// By overriding these methods in TopLevelVisitor we can control which nodes are
/// visited. These are control points for the depth of the traversal;
///  skip_children,  ast_depth
////////////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::TraverseStmt(Stmt *S) {

    // if state::skip_children > 0 we'll skip all until return to level up
    if (parsing_state.skip_children > 0)
        parsing_state.skip_children++;

    // go via the original routine...
    if (!parsing_state.skip_children) {
        parsing_state.ast_depth++;
        RecursiveASTVisitor<TopLevelVisitor>::TraverseStmt(S);
        if (parsing_state.ast_depth > 0)
            parsing_state.ast_depth--;
    }

    if (parsing_state.skip_children > 0)
        parsing_state.skip_children--;

    return true;
}

bool TopLevelVisitor::TraverseDecl(Decl *D) {

    // if state::skip_children > 0 we'll skip all until return to level up
    if (parsing_state.skip_children > 0)
        parsing_state.skip_children++;

    // go via the original routine...
    if (!parsing_state.skip_children) {
        parsing_state.ast_depth++;
        RecursiveASTVisitor<TopLevelVisitor>::TraverseDecl(D);
        if (parsing_state.ast_depth > 0)
            parsing_state.ast_depth--;
    }

    if (parsing_state.skip_children > 0)
        parsing_state.skip_children--;

    return true;
}

//  Obsolete when X is new type
// void TopLevelVisitor::require_parity_X(Expr * pExpr) {
//   // Now parity has to be X (or the same as before?)
//   if (get_parity_val(pExpr) != Parity::x) {
//     reportDiag(DiagnosticsEngine::Level::Error,
//                pExpr->getSourceRange().getBegin(),
//                "Use wildcard parity \"X\" or \"Parity::x\"" );
//   }
// }

//////////////////////////////////////////////////////////////////////////////
/// Process the Field<> -references appearing in this loop, and
/// construct the field_info_list
/////////////////////////////////////////////////////////////////////////////


/// Find with one Idx_expr_evaluator run over the loop body
///  - the values the index of a field reference like U[mu][X], where mu is
///    defined inside the site loop, can have, and
///  - the directions of nearest neighbour references like f[X + mu] or
///    U[mu][X - mu] with a loop local direction, as (index value, direction)
///    pairs, so that only these directions need to be gathered.
/// Returns false if the index values can not be determined. If the directions
/// can not be determined, all directions are gathered.
/// Then the gathers that are needed only for some values of variables defined outside the loop
/// are found, see evaluate_loop_params().

// helper: nearest neighbour reference with a loop local direction. Not the refs synthesized
// for field functions (no fullExpr), their directions are not tracked: all are gathered
static bool has_loop_local_nb_dir(const field_ref &r) {
    return r.is_direction && r.is_loop_local_dir && !r.is_offset && r.deep_k == 0 &&
           r.dirE != nullptr && r.fullExpr != nullptr;
}

// helper: nearest neighbour reference whose direction is not loop local, e.g. f[X + e_x] or
// f[mu][X + d] with d defined outside the loop
static bool has_nb_dir(const field_ref &r) {
    return r.is_direction && !r.is_loop_local_dir && !r.is_offset && r.deep_k == 0 &&
           r.fullExpr != nullptr;
}

bool TopLevelVisitor::analyse_loop_local_field_refs(Stmt *loop_body) {

    bool any = false;    // loop local indices or directions: their values are needed
    bool any_nb = false; // nearest neighbour refs, for conditional gathers
    for (field_ref &r : field_ref_list) {
        if (r.is_loop_local_ref || has_loop_local_nb_dir(r))
            any = true;
        if (has_nb_dir(r))
            any_nb = true;
    }

    Idx_expr_evaluator evaluator{};
    if (!any) {
        // Only for conditional gathers, e.g. f[X + e_x] inside `if (d != e_x)` with d defined
        // outside the loop (see evaluate_loop_params()): if there are variables defined outside
        // the loop that can be loop parameters. A failed evaluation is not an error then, the
        // gathers are just done unconditionally. The vectorized code does not use these.
        if (!any_nb || target.vectorize || find_loop_params(loop_body, evaluator).empty())
            return true;
    }
    // unrelated variables are not tracked, e.g. loops with a run time bound
    evaluator.only_relevant_vars = true;
    bool ok = evaluator.init(global.currentFunctionDecl, loop_body, getASTContext());
    if (ok) {
        for (field_ref &r : field_ref_list) {
            if (r.is_loop_local_ref)
                evaluator.add_expr_to_tracking_list(r.ref_index);
            if (has_loop_local_nb_dir(r)) {
                // the direction together with the index of a field like U[mu]: only the
                // combinations that occur, e.g. U[mu][X - mu] uses e_x with U[e_x] etc.
                std::vector<const Expr *> child_exprs;
                if (r.is_loop_local_ref)
                    child_exprs.push_back(r.ref_index);
                child_exprs.push_back(r.dirE);
                evaluator.add_tuple_to_tracking_list(r.fullExpr, child_exprs);
            }
            // is the reference evaluated, see evaluate_loop_params()
            if (has_nb_dir(r) && !r.is_loop_local_ref)
                evaluator.add_expr_to_tracking_list(r.fullExpr);
        }
        ok = evaluator.exec();
    }

    bool all_found = ok || !any;
    for (field_ref &r : field_ref_list) {
        if (!r.is_loop_local_ref)
            continue;

        const auto [vals, reliable] = evaluator.get_vals_for_expr(r.ref_index);
        if (!ok || vals == nullptr || !reliable) {
            reportDiag(DiagnosticsEngine::Level::Error, r.ref_index->getSourceRange().getBegin(),
                       "Could not determine the values index '%0' of Field '%1' can have in the "
                       "onsites-loop (add option -idx-eval-diags to print internal diagnostics of "
                       "the index eval)",
                       get_stmt_str(r.ref_index).c_str(), get_stmt_str(r.nameExpr).c_str());
            all_found = false;
            continue;
        }
        r.ref_idx_set.clear();
        for (const std::optional<int64_t> &v : *vals)
            r.ref_idx_set.insert(v.value());

        // warn no values: the reference is not on any execution path..
        if (r.ref_idx_set.empty())
            reportDiag(DiagnosticsEngine::Level::Warning, r.fullExpr->getSourceRange().getBegin(),
                       "Field reference '%0' is never executed in the onsites-loop, the index "
                       "'%1' has no possible values",
                       get_stmt_str(r.fullExpr).c_str(), get_stmt_str(r.ref_index).c_str());
    }

    // The directions: X - dir is the opposite direction. A reference that is
    // never evaluated has no directions, it is not executed.
    const int ndirs = number_of_directions();
    bool all_dirs_found = true;
    // If not known, all directions are gathered, reported warning
    auto report_dirs_not_found = [&](const field_ref &r) {
        all_dirs_found = false;
        reportDiag(DiagnosticsEngine::Level::Warning, r.parityExpr->getSourceRange().getBegin(),
                   "Gathering all directions: could not determine the directions in field access "
                   "'%0' in the onsites-loop. May result in unnecesary communications.",
                   get_stmt_str(r.fullExpr).c_str());
    };
    for (field_ref &r : field_ref_list) {
        if (!has_loop_local_nb_dir(r))
            continue;
        r.loop_local_dirs.clear();
        r.loop_local_dirs_known = false;

        const auto [tuples, reliable] = evaluator.get_tuples_for_expr(r.fullExpr);
        if (!ok || tuples == nullptr || !reliable || ndirs <= 0) {
            report_dirs_not_found(r);
            continue;
        }

        bool valid = true;
        for (const Value_tuple &t : *tuples) {
            const int64_t idx = r.is_loop_local_ref ? t.front().value() : 0;
            int64_t dir = t.back().value();
            if (dir < 0 || dir >= ndirs) {
                valid = false;
                break;
            }
            if (r.dir_negate)
                dir = ndirs - 1 - dir;
            r.loop_local_dirs.insert({idx, dir});
        }
        r.loop_local_dirs_known = valid;
        if (!valid)
            report_dirs_not_found(r);
    }

    if (!all_found || !all_dirs_found) {
        if (cmdline::idx_eval_diags) {
            llvm::errs() << "---------- Idx_expr_evaluator internal diagnostics -----------\n";
            evaluator.print_eval_diags(llvm::errs());
            llvm::errs() << "--------------------------------------------------------------\n";
        }
    }

    if (ok)
        evaluate_loop_params(loop_body, evaluator);

    return all_found;
}

/// The variables defined outside the site loop `loop_body` which can be loop parameters, see
/// loop_param_info, with the number of their values. In the order of their first use.
std::vector<std::pair<const VarDecl *, int64_t>>
TopLevelVisitor::find_loop_params(Stmt *loop_body, const Idx_expr_evaluator &evaluator) {

    std::set<const VarDecl *> loop_vars; // defined in the loop
    std::vector<const VarDecl *> used;   // used in the loop, not defined there
    std::function<void(const Stmt *)> walk = [&](const Stmt *S) {
        if (S == nullptr)
            return;
        if (const auto *DS = dyn_cast<DeclStmt>(S)) {
            for (const Decl *D : DS->decls())
                if (const auto *VD = dyn_cast<VarDecl>(D))
                    loop_vars.insert(VD);
        } else if (const auto *DRE = dyn_cast<DeclRefExpr>(S)) {
            if (const auto *VD = dyn_cast<VarDecl>(DRE->getDecl());
                VD && std::find(used.begin(), used.end(), VD) == used.end())
                used.push_back(VD);
        }
        for (const Stmt *child : S->children())
            walk(child);
    };
    walk(loop_body);

    const int ndim = number_of_directions() / 2;
    std::vector<std::pair<const VarDecl *, int64_t>> params;
    for (const VarDecl *VD : used) {
        // a local variable of the function, readable before the loop with its name. Not
        // e.g. a parameter of a lambda in the loop
        if (loop_vars.count(VD) || !isa<FunctionDecl>(VD->getDeclContext()) ||
            VD->getDeclContext() != global.currentFunctionDecl)
            continue;
        const QualType T = VD->getType();
        if (T->isReferenceType() || T.isVolatileQualified() ||
            VD->isUsableInConstantExpressions(*Context) || evaluator.escaped.contains(VD) ||
            !evaluator.is_relevant(VD))
            continue;

        int64_t size = 0;
        if (T->isBooleanType()) {
            size = 2;
        } else if (const auto *ET = T->getAs<EnumType>()) {
            const EnumDecl *ED = ET->getDecl();
            if (ED->getName() == "Direction") {
                // a Direction from foralldir(), negative directions are other values
                size = ndim;
            } else {
                // an enum with values 0 ... n-1
                std::set<int64_t> values;
                for (const EnumConstantDecl *EC : ED->enumerators())
                    values.insert(EC->getInitVal().getExtValue());
                if (!values.empty() && *values.begin() == 0 &&
                    *values.rbegin() == static_cast<int64_t>(values.size()) - 1 &&
                    values.size() <= 16)
                    size = values.size();
            }
        }
        if (size > 0)
            params.push_back({VD, size});
    }
    return params;
}

/// Gathers needed only for some values of the variables defined outside the loop, e.g. d1 in
///     foralldir(d1) onsites(ALL) foralldir(d2) if (d2 != d1) s[X] += f[d2][X + d1];
/// where f[d1] is not gathered in direction d1: evaluate the loop body for each combination of
/// the values of these loop parameters, and record in field_ref::param_use with which
/// combinations each (index value, direction) of the nearest neighbour references is used.
/// The evaluator has been run with unknown values of the parameters, this is used for the
/// other values. See loop_param_info.
void TopLevelVisitor::evaluate_loop_params(Stmt *loop_body, Idx_expr_evaluator &evaluator) {

    loop_param_info &params = loop_info.params;
    params.clear();

    // The references whose uses are recorded. Only the ones that were evaluated with the
    // unknown values: then the evaluation finds them (an expression it does not go into could
    // hide a reference, which then would look unused)
    std::vector<field_ref *> refs;
    for (field_ref &r : field_ref_list) {
        bool seen = false;
        if (has_loop_local_nb_dir(r)) {
            const auto [tuples, reliable] = evaluator.get_tuples_for_expr(r.fullExpr);
            seen = tuples && !tuples->empty();
        } else if (has_nb_dir(r)) {
            const auto [vals, reliable] =
                evaluator.get_vals_for_expr(r.is_loop_local_ref ? r.ref_index : r.fullExpr);
            seen = vals && !vals->empty();
        }
        if (seen)
            refs.push_back(&r);
    }
    if (refs.empty())
        return;

    // the parameters, as many as fit
    std::vector<const VarDecl *> vars;
    for (const auto &[VD, size] : find_loop_params(loop_body, evaluator)) {
        const uint64_t n = (params.n_combos == 0 ? 1 : params.n_combos) * size;
        if (n > loop_param_info::max_combos)
            continue;
        vars.push_back(VD);
        params.names.push_back(VD->getNameAsString());
        params.sizes.push_back(size);
        params.n_combos = n;
    }
    if (vars.empty())
        return;

    const int ndirs = number_of_directions();
    for (uint64_t c = 0; c < params.n_combos; c++) {
        const uint64_t bit = uint64_t(1) << c;
        evaluator.initial_vars.clear();
        uint64_t rest = c;
        for (size_t j = 0; j < vars.size(); j++) {
            evaluator.initial_vars[vars[j]] = rest % params.sizes[j];
            rest /= params.sizes[j];
        }
        if (!evaluator.exec()) {
            params.failed_combos |= bit;
            continue;
        }

        for (field_ref *r : refs) {
            if (has_loop_local_nb_dir(*r)) {
                const auto [tuples, reliable] = evaluator.get_tuples_for_expr(r->fullExpr);
                if (tuples == nullptr || !reliable) {
                    r->param_use_any |= bit;
                    continue;
                }
                for (const Value_tuple &t : *tuples) {
                    const int64_t idx = r->is_loop_local_ref ? t.front().value() : 0;
                    int64_t dir = t.back().value();
                    if (dir < 0 || dir >= ndirs) {
                        r->param_use_any |= bit;
                        break;
                    }
                    if (r->dir_negate)
                        dir = ndirs - 1 - dir;
                    r->param_use[{idx, dir}] |= bit;
                }
            } else if (r->is_loop_local_ref) {
                // the index values with which the reference is evaluated
                const auto [vals, reliable] = evaluator.get_vals_for_expr(r->ref_index);
                if (vals == nullptr || !reliable) {
                    r->param_use_any |= bit;
                    continue;
                }
                for (const std::optional<int64_t> &v : *vals)
                    r->param_use[{v.value(), -1}] |= bit;
            } else {
                // is the reference evaluated (its value is not an integer, it is unknown)
                const auto [vals, reliable] = evaluator.get_vals_for_expr(r->fullExpr);
                if (vals == nullptr)
                    r->param_use_any |= bit;
                else if (!vals->empty())
                    r->param_use[{0, -1}] |= bit;
            }
        }
    }
    evaluator.initial_vars.clear();

    for (field_ref *r : refs)
        r->param_use_known = true;
}


/// The number of elements of `base`, if it is an array or std::array, otherwise nullopt
static std::optional<uint64_t> static_array_size(const Expr *base, ASTContext &ctx) {
    const QualType type =
        base->IgnoreParenImpCasts()->getType().getNonReferenceType().getCanonicalType();
    if (const ConstantArrayType *CAT = ctx.getAsConstantArrayType(type))
        return CAT->getSize().getZExtValue();
    if (const auto *CTSD =
            dyn_cast_or_null<ClassTemplateSpecializationDecl>(type->getAsCXXRecordDecl())) {
        const TemplateArgumentList &args = CTSD->getTemplateArgs();
        if (CTSD->getName() == "array" && CTSD->isInStdNamespace() && args.size() == 2 &&
            args[1].getKind() == TemplateArgument::Integral)
            return args[1].getAsIntegral().getZExtValue();
    }
    return std::nullopt;
}

/// Emit warning about the index values of a field with a loop local index, e.g. array_of_fields[i],
/// if they may be out of the bounds of array_of_fields: all the fields array_of_fields[i] may be
/// accessed before the loop, also for values that are never used if the analysis over-approximates
/// them, e.g. for conditions it can not evaluate. For example: const int na = n_active; // 2 at run
/// time onsites (ALL) {
///     for (int i = 0; i < 4; i++)
///         if (i < na) f[X] += array_of_fields[i][X];   // = std::array<Field<double>, 2>
/// }
/// the above would get possible values for i={0,1,2,3} and generate checks for those, leading to
/// out of bounds accessess of array_of_fields..
/// TODO: could try to handle these cases better..
///
/// No warning if the values are within the size of an array or std::array, or if a
/// Direction index is in [0, NDIM) (GaugeField etc. have NDIM elements). An error if the size of
/// an array or std::array is known and the values exceed it. Returns false on error.
bool TopLevelVisitor::check_loop_local_ref_bounds(const field_info &fi) {
    if (!fi.is_loop_local_ref || fi.ref_idx_set.empty())
        return true;

    const field_ref *first = nullptr;
    std::string indices; // the index expressions
    std::set<std::string> seen;
    for (const field_ref *ref : fi.ref_list) {
        if (!ref->is_loop_local_ref)
            continue;
        if (first == nullptr)
            first = ref;
        const std::string idx = get_stmt_str(ref->ref_index);
        if (seen.insert(idx).second)
            indices += (indices.empty() ? "" : ", ") + idx;
    }
    if (first == nullptr)
        return true;

    const int64_t min = *fi.ref_idx_set.begin();
    const int64_t max = *fi.ref_idx_set.rbegin();
    const std::optional<uint64_t> size = static_array_size(first->ref_base, *Context);

    if (size.has_value() && min >= 0 && static_cast<uint64_t>(max) < *size)
        return true;
    if (!size.has_value() && fi.ref_index_type == "Direction" && min >= 0 &&
        max < number_of_directions() / 2)
        return true;

    std::string msg = "The index analysis gives a range `" + indices + "` = [" + std::to_string(min) +
                      " ... " + std::to_string(max) + "] for Field '" + fi.old_name + "'";
    if (size.has_value()) {
        // the generated code is certain to access out of bounds: an error
        msg += ", but '" + fi.ref_base_str + "' has " + std::to_string(*size) +
               " elements. The generated code accesses the fields of all these index values "
               "before the loop, which would be out of bounds (the values can be an "
               "over-approximation of the values used at run time).";
        reportDiag(DiagnosticsEngine::Level::Error, first->ref_index->getSourceRange().getBegin(),
                   "%0", msg.c_str());
        return false;
    } else {
        msg += ". The generated code accesses the fields of all these index values before the "
               "loop: make sure '" +
               fi.ref_base_str + "' has ";
        msg += (min >= 0) ? "at least " + std::to_string(max + 1) + " elements"
                          : "elements for all these index values";
        msg += ", otherwise the program may crash";
    }
    reportDiag(DiagnosticsEngine::Level::Warning, first->ref_index->getSourceRange().getBegin(),
               "%0", msg.c_str());
    return true;
}


/// The number of directions NDIRS = 2 * NDIM, TODO: is this the best way to do this...
int TopLevelVisitor::number_of_directions() {
    static int ndirs = -1;
    if (ndirs < 0) {
        ndirs = 0;
        std::string arg;
        if (is_macro_defined("NDIM", &arg)) {
            const int ndim = std::atoi(arg.c_str());
            if (ndim >= 1)
                ndirs = 2 * ndim;
        } else {
            assert(false &&
                   "The macro NDIM is not defined. Dont know what to do regarding directions..");
        }
    }
    return ndirs;
}


/// The directions to gather before the loop for the Field variable `name` of
/// field l (one of l.outside_loop_names()), as Direction expressions, each with a guard if the
/// gather is needed only for some values of the loop parameters (see loop_param_info).
/// std::nullopt: gather all directions, because a direction depends on a loop
/// local variable whose values are not known.
std::optional<std::vector<gather_dir>>
TopLevelVisitor::gather_directions(const field_info &l, const std::string &name) {

    if (l.is_loop_local_dir && !l.loop_local_dirs_known)
        return std::nullopt;

    // the index value of the Field variable, 0 if the field does not have a loop local index
    int64_t idx = 0;
    if (l.is_loop_local_ref) {
        auto value = l.ref_idx_set.begin();
        for (const std::string &n : l.outside_loop_names()) {
            if (n == name) {
                idx = *value;
                break;
            }
            ++value;
        }
    }

    const int ndirs = number_of_directions();
    const loop_param_info &params = loop_info.params;

    // the combinations of the loop parameter values with which the references use the index
    // value idx and direction dir (-1 for the direction of the reference), see field_ref
    auto combos = [&](const std::vector<field_ref *> &refs, int64_t dir) -> uint64_t {
        uint64_t mask = 0;
        for (const field_ref *r : refs) {
            if (!r->param_use_known)
                return params.all_combos();
            mask |= r->param_use_any;
            if (const auto it = r->param_use.find({idx, dir}); it != r->param_use.end())
                mask |= it->second;
        }
        return mask;
    };

    // the directions, a direction number (-1 if not known) is gathered once
    struct entry {
        std::string dir;
        int64_t number;
        uint64_t mask;
    };
    std::vector<entry> entries;
    auto add = [&](const std::string &dir, int64_t number, uint64_t mask) {
        if (number >= 0) {
            for (entry &e : entries) {
                if (e.number == number) {
                    e.mask |= mask;
                    return;
                }
            }
        }
        entries.push_back({dir, number, mask});
    };

    for (const dir_ptr &d : l.dir_list) {
        if (d.count == 0 || d.is_loop_local_dir)
            continue;
        int64_t number = -1;
        if (d.is_constant_direction && ndirs > 0) {
            // constant_value is the direction, + NEG_DIR_CONST_OFFSET for X - dir
            number = (d.constant_value >= NEG_DIR_CONST_OFFSET)
                         ? ndirs - 1 - (d.constant_value - NEG_DIR_CONST_OFFSET)
                         : d.constant_value;
        }
        add(d.direxpr_s, number, combos(d.ref_list, -1));
    }
    if (l.is_loop_local_dir) {
        const auto it = l.loop_local_gather_dirs.find(idx);
        if (it != l.loop_local_gather_dirs.end()) {
            std::vector<field_ref *> refs;
            for (field_ref *r : l.ref_list)
                if (r->is_loop_local_dir && !r->is_offset && r->deep_k == 0)
                    refs.push_back(r);
            for (int64_t n : it->second)
                add("static_cast<Direction>(" + std::to_string(n) + ")", n, combos(refs, n));
        }
    }

    std::vector<gather_dir> dirs;
    for (const entry &e : entries) {
        std::string guard;
        const uint64_t mask = e.mask | params.failed_combos;
        if (params.n_combos > 0 && (mask & params.all_combos()) != params.all_combos()) {
            std::stringstream ss;
            ss << "if (HILA_param_bit_ & 0x" << std::hex
               << (mask | loop_param_info::other_values_bit) << "ull) ";
            guard = ss.str();
        }
        dirs.push_back({e.dir, guard});
    }
    return dirs;
}

/// The declaration of HILA_param_bit_ used in the guards of the gathers, see loop_param_info.
/// Empty if there are no guards
std::string TopLevelVisitor::loop_param_bit_decl() {
    const loop_param_info &params = loop_info.params;
    // the vectorized code does not use gather_directions()
    if (params.n_combos == 0 || target.vectorize)
        return "";

    bool guards = false;
    for (const field_info &l : field_info_list)
        for (const std::string &name : l.outside_loop_names())
            if (const auto dirs = gather_directions(l, name))
                for (const gather_dir &d : *dirs)
                    guards = guards || !d.guard.empty();
    if (!guards)
        return "";

    std::string in_range, combo, names;
    int64_t stride = 1;
    for (size_t j = 0; j < params.names.size(); j++) {
        names += (j > 0 ? ", " : "") + params.names[j];
        const std::string v = "static_cast<uint64_t>(" + params.names[j] + ")";
        in_range += (j > 0 ? " && " : "") + v + " < " + std::to_string(params.sizes[j]);
        combo += (j > 0 ? " + " : "") + (stride > 1 ? std::to_string(stride) + " * " : "") + v;
        stride *= params.sizes[j];
    }
    return "// the combination of the values of " + names +
           " for the gathers, see loop_param_info in hilapp\n"
           "const uint64_t HILA_param_bit_ = (" +
           in_range + ") ? uint64_t(1) << (" + combo + ") : uint64_t(1) << 63;\n";
}

/////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::check_field_ref_list() {

    bool no_errors = true;

    global.assert_loop_parity = false;

    field_info_list.clear();

    // find the field_info of field expression nameExpr, add new if not found.
    // For a field with a loop local index give also the reference p: these with the same base,
    // e.g. U[mu] in two foralldir(mu) loops or U[mu] and U[nu], are the same field. They have the
    // same set of fields they can be, and in the loop body each reference uses its own expression.
    auto find_field_info = [&](Expr *nameExpr, const field_ref *p = nullptr) -> field_info * {
        const bool loop_local_ref = (p != nullptr && p->is_loop_local_ref);
        std::string ref_index_type;
        if (loop_local_ref)
            ref_index_type =
                p->ref_index->getType().getUnqualifiedType().getCanonicalType().getAsString(PP);

        // search for duplicates
        for (field_info &li : field_info_list) {
            if (loop_local_ref
                    ? (li.is_loop_local_ref && li.ref_base_str == get_stmt_str(p->ref_base) &&
                       li.ref_index_type == ref_index_type)
                    : (!li.is_loop_local_ref && is_duplicate_expr(li.nameExpr, nameExpr))) {
                return &li;
            }
        }

        field_info lfv;
        lfv.old_name = get_stmt_str(nameExpr);
        // all template arguments, Field<T, BC>
        lfv.type_template =
            nameExpr->getType().getCanonicalType().getUnqualifiedType().getAsString(PP_full);
        if (lfv.type_template.find("Field", 0) != 0) {
            reportDiag(DiagnosticsEngine::Level::Error, nameExpr->getSourceRange().getBegin(),
                       "confused: type of Field expression?");
            no_errors = false;
        }
        lfv.type_template.erase(0, 5); // Remove "Field"  from Field<T, BC>

        // element type T of Field<T, BC>, from the template argument
        lfv.element_type = field_element_type(nameExpr->getType(), PP);

        lfv.nameExpr = nameExpr; // store the first nameExpr to this field

        if (loop_local_ref) {
            lfv.is_loop_local_ref = true;
            lfv.ref_base_str = get_stmt_str(p->ref_base);
            lfv.ref_index_type = ref_index_type;
        }

        field_info_list.push_back(lfv);
        return &field_info_list.back();
    };

    for (field_ref &p : field_ref_list) {

        field_info *fip = find_field_info(p.nameExpr, &p);

        // now fip points to the right info element
        // copy that to lf reference
        p.info = fip;

        // a field with a loop local index may be any of the fields with the possible values
        fip->ref_idx_set.insert(p.ref_idx_set.begin(), p.ref_idx_set.end());

        if (p.is_written && !fip->is_written) {
            // first write to this field var
            fip->first_assign_seq = p.sequence;
            fip->is_written = true;
        }

        // note special treatment of file[X] -read: it is real read only if it
        // comes before or at the same time than assign
        if (p.is_read) {
            if (p.is_direction) {
                fip->is_read_nb = true;
            } else if (!fip->is_written || fip->first_assign_seq >= p.sequence) {
                fip->is_read_atX = true;
            }
        }

        if (p.is_offset)
            fip->is_read_offset = true;

        // save expr record
        fip->ref_list.push_back(&p);

        if (p.is_direction) {

            if (p.is_loop_local_dir) {
                fip->is_loop_local_dir = true;

                // the directions to gather for the loop local direction, see
                // analyse_loop_local_field_refs()
                if (!p.is_offset && p.deep_k == 0) {
                    if (!p.loop_local_dirs_known)
                        fip->loop_local_dirs_known = false;
                    for (const auto &[idx, dir] : p.loop_local_dirs)
                        fip->loop_local_gather_dirs[idx].insert(dir);
                }
            }

            // does this dir with this field name exist before?
            // Use is_duplicate_expr() to resolve the ptr, it has (some) intelligence to
            // find equivalent constant expressions
            // TODO: use better method?
            bool found = false;
            for (dir_ptr &dp : fip->dir_list) {
                if (dp.deep_k != p.deep_k) {
                    found = false; // deep halo refs only with equal depth
                } else if (p.is_constant_direction) {
                    found = (dp.is_constant_direction && dp.constant_value == p.constant_value);
                } else if (dp.parityExpr != nullptr && p.parityExpr != nullptr) {
                    found = is_duplicate_expr(dp.parityExpr, p.parityExpr);
                } else if (dp.dirE != nullptr && p.dirE != nullptr) {
                    // field function refs have only the direction expression
                    found = !dp.is_constant_direction && dp.dir_negate == p.dir_negate &&
                            is_duplicate_expr(dp.dirE, p.dirE);
                } else if (dp.deep_k > 0) {
                    // field function deep halo refs: direction expression or constant
                    found = dp.deep_negate == p.deep_negate &&
                            ((dp.deep_dirExpr && p.deep_dirExpr &&
                              is_duplicate_expr(dp.deep_dirExpr, p.deep_dirExpr)) ||
                             (!dp.deep_dirExpr && !p.deep_dirExpr &&
                              dp.deep_dir_str == p.deep_dir_str));
                } else if (dp.is_offset && p.is_offset) {
                    // field function offsets: the offset as text, without whitespace
                    auto strip = [](std::string s) {
                        s.erase(std::remove_if(s.begin(), s.end(),
                                               [](unsigned char c) { return std::isspace(c); }),
                                s.end());
                        return s;
                    };
                    found = strip(dp.direxpr_s) == strip(p.direxpr_s);
                } else {
                    found = false;
                }

                if (found) {
                    dp.count += (p.is_offset == false && p.deep_k == 0); // only nn in count
                    dp.ref_list.push_back(&p);
                    break;
                }
            }

            if (!found) {
                dir_ptr dp;
                dp.parityExpr = p.parityExpr;
                dp.dirE = p.dirE;
                dp.dir_negate = p.dir_negate;
                dp.count = (p.is_offset == false && p.deep_k == 0);
                dp.is_offset = p.is_offset;
                dp.deep_k = p.deep_k;
                dp.deep_dirExpr = p.deep_dirExpr;
                dp.deep_negate = p.deep_negate;
                dp.deep_dir_str = p.deep_dir_str;
                dp.is_constant_direction = p.is_constant_direction;
                dp.constant_value = p.constant_value;
                dp.is_loop_local_dir = p.is_loop_local_dir;
                dp.direxpr_s = p.direxpr_s; // copy the string expr of Direction

                dp.ref_list.push_back(&p);

                fip->dir_list.push_back(dp);
            }
        } // Direction
    } // p-loop

    // Fields accessed in field functions (field_function.cpp).  In the value form the
    // accesses are in field_ref_list.  Otherwise neighbours are accessed with the
    // direction unknown here, gather all directions as with loop local dirs
    for (field_function_call &fc : field_function_call_list) {
        if (fc.ffi->value_form)
            continue;
        for (unsigned i = 0; i < fc.call->getNumArgs() && i < fc.ffi->param_kind.size(); i++) {
            Expr *arg = fc.call->getArg(i);
            if (fc.ffi->param_kind[i] != ff_param::FIELD || isa<CXXDefaultArgExpr>(arg))
                continue;

            field_info *fip = find_field_info(arg->IgnoreImplicit());
            if (fc.ffi->read_nb[i]) {
                fip->is_read_nb = true;
                fip->is_loop_local_dir = true;
                // the directions are not known: all are gathered, see gather_directions()
                fip->loop_local_dirs_known = false;
            }
            if (fc.ffi->read_atX[i])
                fip->is_read_atX_in_func = true;
        }
    }

    // A field written in the loop cannot be read in a field function which accesses the
    // field: the value at X is written at the end of the loop body.  In the value form the
    // value is passed as usual
    for (field_function_call &fc : field_function_call_list) {
        if (fc.ffi->value_form)
            continue;
        for (unsigned i = 0; i < fc.call->getNumArgs() && i < fc.ffi->param_kind.size(); i++) {
            Expr *arg = fc.call->getArg(i);
            if (fc.ffi->param_kind[i] != ff_param::FIELD || isa<CXXDefaultArgExpr>(arg))
                continue;
            if (find_field_info(arg->IgnoreImplicit())->is_written) {
                reportDiag(DiagnosticsEngine::Level::Error, arg->getBeginLoc(),
                           "Field '%0' is assigned to in this loop and cannot be passed to a "
                           "field function (prototype limitation)",
                           get_stmt_str(arg).c_str());
                no_errors = false;
            }
        }
    }

    // Deep halo refs cannot be used if the field is written in the loop (the halo would
    // be read while the field changes).  Use the shift-copy method for these.
    for (field_info &l : field_info_list) {
        if (l.is_written) {
            for (dir_ptr &dp : l.dir_list) {
                if (dp.deep_k > 0) {
                    dp.deep_k = 0;
                    dp.is_offset = true;
                    for (field_ref *r : dp.ref_list) {
                        r->deep_k = 0;
                        r->is_offset = true;
                    }
                    l.is_read_offset = true;
                }
            }
        }
    }

    // A field with a loop local index, e.g. U[mu], may be the same Field as a field written in
    // the loop, e.g. U[e_x]. That is not supported..
    for (field_info &l : field_info_list) {
        if (!l.is_loop_local_ref)
            continue;
        for (field_info &w : field_info_list) {
            if (!w.is_written)
                continue;
            std::string w_base = w.old_name;
            Expr *wn = w.nameExpr->IgnoreParenImpCasts();
            if (auto *OC = dyn_cast<CXXOperatorCallExpr>(wn);
                OC && OC->getOperator() == OO_Subscript && OC->getNumArgs() == 2)
                w_base = get_stmt_str(OC->getArg(0));
            else if (auto *ASE = dyn_cast<ArraySubscriptExpr>(wn))
                w_base = get_stmt_str(ASE->getBase());

            if (w_base == l.ref_base_str || w.old_name == l.ref_base_str) {
                reportDiag(DiagnosticsEngine::Level::Error, l.nameExpr->getSourceRange().getBegin(),
                           "Field '%0' may be the same Field as '%1', which is assigned to in "
                           "the onsites-loop. This is not supported.",
                           l.old_name.c_str(), w.old_name.c_str());
                no_errors = false;
            }
        }
        if (!check_loop_local_ref_bounds(l))
            no_errors = false;
    }

    for (field_info &l : field_info_list) {

        // Check if the field can be vectorized

        l.vecinfo = inspect_field_type(l.nameExpr);

        // check for f[ALL] = f[X+dir] -type use, which is undefined

        if (l.is_written && l.dir_list.size() > 0) {

            // There may be error, find culprits
            bool found_error = false;
            for (field_ref *p : l.ref_list) {
                if (p->is_direction && !p->is_written && !p->is_offset &&
                    !(loop_info.has_pragma_safe &&
                      find_word(loop_info.pragma_safe_args, get_stmt_str(p->nameExpr)) !=
                          std::string::npos)) {

                    if (loop_info.parity_value == Parity::all) {

                        // field function refs: point to the call
                        Expr *where = p->fullExpr ? p->fullExpr : p->ff_call;
                        reportDiag(DiagnosticsEngine::Level::Error,
                                   where->getSourceRange().getBegin(),
                                   "simultaneous access '%0' and assignment '%1' not "
                                   "allowed with parity ALL",
                                   get_stmt_str(where).c_str(), l.old_name.c_str());
                        no_errors = false;
                        found_error = true;

                    } else if (false && loop_info.parity_value == Parity::none) {
                        reportDiag(DiagnosticsEngine::Level::Remark,
                                   p->parityExpr->getSourceRange().getBegin(),
                                   "simultaneous access '%0' and assignment to '%1' is "
                                   "allowed "
                                   "only when parity %2 is EVEN or ODD.  Inserting "
                                   "assertion to ensure that.",
                                   get_stmt_str(p->fullExpr).c_str(), l.old_name.c_str(),
                                   loop_info.parity_text.c_str());
                        found_error = true;
                    }
                }
            }

            if (found_error) {
                for (field_ref *p : l.ref_list) {
                    if (p->is_written) {
                        reportDiag(DiagnosticsEngine::Level::Note,
                                   p->fullExpr->getSourceRange().getBegin(),
                                   "location of assignment");
                    }
                }
            }
        }
    }
    return no_errors;
}

/////////////////////////////////////////////////////////////////////////////
/// Check now that the references to variables are as required
/////////////////////////////////////////////////////////////////////////////

void TopLevelVisitor::check_var_info_list() {

    for (var_info &vi : var_info_list) {
        if (!vi.is_loop_local && !vi.is_raw) {
            if (vi.reduction_type != reduction::NONE) {
                if (false && vi.refs.size() > 1) {
                    // reduction only once
                    int i = 0;
                    for (auto &vr : vi.refs) {
                        if (vr.assignop == "+=" || vr.assignop == "*=") {
                            reportDiag(DiagnosticsEngine::Level::Error,
                                       vr.ref->getSourceRange().getBegin(),
                                       "reduction variable \'%0\' used more than once "
                                       "within one site loop",
                                       vi.name.c_str());
                            break;
                        }
                        i++;
                    }
                    int j = 0;
                    for (auto &vr : vi.refs) {
                        if (j != i)
                            reportDiag(DiagnosticsEngine::Level::Remark,
                                       vr.ref->getSourceRange().getBegin(),
                                       "other reference to \'%0\'", vi.name.c_str());
                        j++;
                    }
                }

            } else if (vi.is_special_reduction_type) {
                // Use Reduction<> -type vars only as reductions
                for (auto &vr : vi.refs) {
                    reportDiag(DiagnosticsEngine::Level::Error, vr.ref->getSourceRange().getBegin(),
                               "variables of type Reduction<T> are restricted only for reductions "
                               "(on the lhs of \'+=\')");
                }

            } else if (vi.is_assigned) {
                // now not reduction
                for (auto &vr : vi.refs) {
                    if (vr.is_assigned)
                        reportDiag(DiagnosticsEngine::Level::Error,
                                   vr.ref->getSourceRange().getBegin(),
                                   "cannot assign to variable defined outside site loop "
                                   "(unless reduction \'+=\' or \'*=\')");
                }
            }

            // Check if product reduction is done for legal variables
            if (vi.reduction_type == reduction::PRODUCT) {
                legal_types default_legal_types;
                default_legal_types.add_type("class Reduction");
                std::string var_type = vi.decl->getType().getCanonicalType().getAsString();
                const bool allowed_reduction_type = default_legal_types.check_if_legal(var_type);
                if (!allowed_reduction_type) {
                    for (auto &vr : vi.refs) {
                        reportDiag(DiagnosticsEngine::Level::Error,
                                   vr.ref->getSourceRange().getBegin(),
                                   "\nProduct reduction variable of type \'%0\' not "
                                   "allowed. \nMust be of type: \'%1\'",
                                   var_type.c_str(), default_legal_types.as_string().c_str());
                    }
                }
            }
        }
    }

    // iterate through var_info_list until no more is_site_dependent -relations found
    // this should not leave any corner cases behind

    int found;
    do {
        found = 0;
        for (var_info &vi : var_info_list) {
            if (vi.is_site_dependent == false) {
                for (var_info *d : vi.dependent_vars)
                    if (d->is_site_dependent) {
                        vi.is_site_dependent = true;
                        found++;
                        break; // go to next var
                    }
            }
        }
    } while (found > 0);

    // and also get the vectorized type for them, to be prepared...

    if (target.vectorize) {
        for (var_info &vi : var_info_list)
            if (!vi.is_raw) {
                vi.vecinfo.is_vectorizable = is_vectorizable_type(vi.type, vi.vecinfo);
            }
    }
}

////////////////////////////////////////////////////////////////////////////////////////
/// flag_error = true by default in toplevelvisitor.h

SourceRange TopLevelVisitor::getRangeWithSemicolon(Stmt *S, bool flag_error) {
    return getRangeWithSemicolon(S->getSourceRange(), flag_error);
}

SourceRange TopLevelVisitor::getRangeWithSemicolon(SourceRange SR, bool flag_error) {
    SourceRange range(SR.getBegin(), Lexer::findLocationAfterToken(SR.getEnd(), tok::semi,
                                                                   TheRewriter.getSourceMgr(),
                                                                   Context->getLangOpts(), false));
    if (!range.isValid()) {
        if (flag_error) {
            reportDiag(DiagnosticsEngine::Level::Fatal, SR.getEnd(),
                       "expecting ';' after expression");
        }
        // put a valid value in any case
        range = SR;
    }

    // llvm::errs() << "Range w semi: " << TheRewriter.getRewrittenText(range) << '\n';
    return range;
}

bool TopLevelVisitor::hasSemicolonAfter(SourceRange sr) {

    SourceLocation s = getSourceLocationAtEndOfRange(sr);
    do {
        s = s.getLocWithOffset(1);
    } while (std::isspace(getChar(s)));
    return getChar(s) == ';';
}

/////////////////////////////////////////////////////////////////////////////
/// Variable decls inside site loops, but also some outside
/////////////////////////////////////////////////////////////////////////////

static const std::vector<const char *> disallowed_types{
    "Field<",      "Reduction<",   "ReductionVector<", "SiteSelect",
    "hila::timer", "std::vector<", "std::array<",      "std::list<"};

bool TopLevelVisitor::is_disallowed_decl_type(VarDecl *var) {
    if (!var)
        return false;

    std::string typestr = var->getType().getCanonicalType().getUnqualifiedType().getAsString(PP);

    for (const char *p : disallowed_types) {
        if (typestr.find(p, 0) < std::string::npos) {
            std::string tname = p;
            if (tname.back() == '<')
                tname.push_back('>');

            reportDiag(DiagnosticsEngine::Level::Error, var->getSourceRange().getBegin(),
                       "cannot declare variables of type %0 within site loops", tname.c_str());
            return true;
        }
    }
    return false;
}

/////////////////////////////////////////////////////////////////////////////
/// Variable decls inside site loops, but also some outside
/////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::VisitVarDecl(VarDecl *var) {

    if (var->getName().str() == "X") {
        static bool second_def = false;
        if (second_def) {
            reportDiag(DiagnosticsEngine::Level::Warning, var->getSourceRange().getBegin(),
                       "declaring variable 'X' may shadow the site index X");
        }
        second_def = true;
    }

    // if (var->getName().str() == "I") {
    //     static bool second_def = false;
    //     if (second_def) {
    //         reportDiag(DiagnosticsEngine::Level::Warning, var->getSourceRange().getBegin(),
    //                    "Declaring variable 'I' may shadow the imaginary unit I");
    //     }
    //     second_def = true;
    // }


    // and then loop body statements
    if (parsing_state.in_loop_body) {
        // for now care only loop body variable declarations

        if (!var->hasLocalStorage()) {
            reportDiag(DiagnosticsEngine::Level::Error, var->getSourceRange().getBegin(),
                       "static or external variable declarations not allowed within "
                       "site loops");
            return true;
        }

        if (var->isStaticLocal()) {
            reportDiag(DiagnosticsEngine::Level::Error, var->getSourceRange().getBegin(),
                       "cannot declare static variables inside site loops");
            return true;
        }

        if (is_disallowed_decl_type(var)) {
            parsing_state.skip_children = 1;
            return true;
        }

        // Now it should be automatic local variable decl

        add_var_to_decl_list(var, parsing_state.scope_level);
    }

    return true;
}

///////////////////////////////////////////////////////////////////////////

void TopLevelVisitor::ast_dump_header(const char *s, const SourceRange sr_in, bool is_function) {
    SourceRange sr = sr_in;
    unsigned linenumber = srcMgr.getSpellingLineNumber(sr.getBegin());
    std::string name = srcMgr.getFilename(sr.getBegin()).str();

    // check if it is macro
    if (sr.getBegin().isMacroID()) {
        CharSourceRange CSR = TheRewriter.getSourceMgr().getImmediateExpansionRange(sr.getBegin());
        sr = CSR.getAsRange();
    }

    if (!is_function) {
        std::string source = TheRewriter.getRewrittenText(sr);
        auto n = source.find('\n');

        if (n == std::string::npos) {
            llvm::errs() << "**** AST dump of " << s << " \'" << source << "\' on line "
                         << linenumber << " in file " << name << '\n';
        } else {
            llvm::errs() << "**** AST dump of " << s << " starting with \'" << source.substr(0, n)
                         << "\' on line " << linenumber << " in file " << name << '\n';
        }
    } else {
        llvm::errs() << "**** AST dump of declaration of function '" << s << "' on line "
                     << linenumber << " in file " << name << '\n';
    }
}

void TopLevelVisitor::ast_dump(const Stmt *S) {
    ast_dump_header("statement", S->getSourceRange(), false);
    S->dumpColor();
    llvm::errs() << "*****************************\n";
}

void TopLevelVisitor::ast_dump(const Decl *D) {
    ast_dump_header("declaration", D->getSourceRange(), false);
    D->dumpColor();
    llvm::errs() << "*****************************\n";
}

void TopLevelVisitor::ast_dump(const FunctionDecl *D) {
    ast_dump_header(D->getQualifiedNameAsString().c_str(), D->getSourceRange(), true);
    D->dumpColor();
    llvm::errs() << "*****************************\n";
}

///////////////////////////////////////////////////////////////////////////////

void TopLevelVisitor::remove_vars_out_of_scope(unsigned level) {
    while (var_decl_list.size() > 0 && var_decl_list.back().scope > level)
        var_decl_list.pop_back();
}

//////////////////////////////////////////////////////////////////////////////
/// Find if the Stmt starts onsites() -loop
//////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::is_onsites(Stmt *s) {

    ForStmt *f = dyn_cast<ForStmt>(s);
    if (f) {
        SourceLocation startloc = f->getSourceRange().getBegin();

        if (startloc.isMacroID()) {
            Preprocessor &pp = myCompilerInstance->getPreprocessor();
            if (pp.getImmediateMacroName(startloc) == site_loop_name) {
                // Now we know it is onsites-macro
                return true;
            }
        }
    }
    return false;
}


///////////////////////////////////////////////////////////////////////////////
/// VisitStmt is called for each statement in AST.  Thus, when traversing the
/// AST or part of it we start here, and branch off depending on the statements
/// and parsing_state.lags
///////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::VisitStmt(Stmt *s) {

    if (parsing_state.ast_depth <= 1 && has_pragma(s, pragma_hila::AST_DUMP)) {
        ast_dump(s);
    }

    // Entry point when inside onsites() or Field[par] = .... body
    if (parsing_state.in_loop_body) {
        return handle_loop_body_stmt(s);
    }

    // loop of type "onsites(p)"
    // Defined as a macro, needs special macro handling
    if (is_onsites(s)) {

        ForStmt *f = cast<ForStmt>(s);
        SourceLocation startloc = f->getSourceRange().getBegin();

        CharSourceRange CSR = TheRewriter.getSourceMgr().getImmediateExpansionRange(startloc);
        std::string macro = TheRewriter.getRewrittenText(CSR.getAsRange());
        bool internal_error = true;

        // llvm::errs() << "MACRO STRING " << macro << '\n';

        loop_info.has_pragma_novector = has_pragma(s, pragma_hila::NOVECTOR);
        loop_info.has_pragma_access =
            has_pragma(s, pragma_hila::ACCESS, &loop_info.pragma_access_args);
        loop_info.has_pragma_omp_parallel_region =
            has_pragma(s, pragma_hila::IN_OMP_PARALLEL_REGION);
        loop_info.has_pragma_safe = has_pragma(s, pragma_hila::SAFE, &loop_info.pragma_safe_args);

        DeclStmt *init = dyn_cast<DeclStmt>(f->getInit());
        if (init && init->isSingleDecl()) {
            VarDecl *vd = dyn_cast<VarDecl>(init->getSingleDecl());
            if (vd) {
                const Expr *ie = vd->getInit();
                if (ie) {
                    loop_info.parity_expr = ie;
                    loop_info.parity_value = get_parity_val(loop_info.parity_expr);
                    loop_info.parity_text = remove_initial_whitespace(
                        macro.substr(site_loop_name.length(), std::string::npos));

                    global.full_loop_text = macro + " " + get_stmt_str(f->getBody());

                    // Delete "onsites()" -text

                    // TheRewriter.RemoveText(CSR);
                    writeBuf->remove(CSR);

                    handle_full_loop_stmt(f->getBody(), false);
                    internal_error = false;
                }
            }
        }
        if (internal_error) {
            reportDiag(DiagnosticsEngine::Level::Error, f->getSourceRange().getBegin(),
                       "\'onsites\'-macro: not a Parity type argument");
            return true;
        }

        return true;
    }

    //  Starting point for fundamental operation
    //  Field[par] = ....  version with Field<class>
    //  Arg(0)  is the LHS of assignment

    CXXOperatorCallExpr *OP = dyn_cast<CXXOperatorCallExpr>(s);
    bool found = false;
    if (OP && OP->isAssignmentOp() && is_field_parity_expr(OP->getArg(0)->IgnoreImplicit())) {
        found = true;
    } else {
        // check also Field<double> or some other non-class var
        BinaryOperator *BO = dyn_cast<BinaryOperator>(s);
        if (BO && BO->isAssignmentOp() && is_field_parity_expr(BO->getLHS()->IgnoreImplicit()))
            found = true;
    }

    if (found) {

        loop_info.has_pragma_novector = has_pragma(s, pragma_hila::NOVECTOR);
        loop_info.has_pragma_access =
            has_pragma(s, pragma_hila::ACCESS, &loop_info.pragma_access_args);
        loop_info.has_pragma_safe = has_pragma(s, pragma_hila::SAFE, &loop_info.pragma_safe_args);

        SourceRange full_range = getRangeWithSemicolon(s, false);
        global.full_loop_text = TheRewriter.getRewrittenText(full_range);

        handle_full_loop_stmt(s, true);
        return true;
    }

    // And, for correct level for pragma handling - turns to 0 for stmts inside
    if (isa<CompoundStmt>(s))
        parsing_state.ast_depth = -1;

    // new stuff: if there is field[coordinate], modify these to appropriate
    // functions

    if (handle_field_with_coordinate_stmt(s))
        return true;


    // Check also global var refs, modify (these are possibly used in kernels...)
    if (auto *CE = dyn_cast<CallExpr>(s)) {
        if (handle_global_var_method_call(CE)) {
            parsing_state.skip_children = 1;
            return true;
        }
    }


    //  Finally, if we get to a Field[Parity] -expression without a loop or assignment
    //  flag error
    Expr *E = dyn_cast<Expr>(s);

    if (E && is_field_parity_expr(E)) {
        reportDiag(DiagnosticsEngine::Level::Error, E->getSourceRange().getBegin(),
                   "Field[Parity] -expression is allowed only in LHS of Field assignment "
                   "statements (Field[par] = ...)");
        parsing_state.skip_children = 1;
        return true;

    } else if (E && is_field_with_X_expr(E)) {
        reportDiag(DiagnosticsEngine::Level::Error, E->getSourceRange().getBegin(),
                   "Field[X] -expressions allowed only in site loops");
        parsing_state.skip_children = 1;
        return true;
    }


    return true;
}

////////////////////////////////////////////////////////////////////////
/// Handle Field[Coordinate] -expressions
////////////////////////////////////////////////////////////////////////

// check that expr contains field[coord], and it is not handled
// before. Handling marked by removing tailing ]!!

bool TopLevelVisitor::handle_field_coordinate_expr(Expr *e) {
    if (is_field_with_coordinate(e)) {
        e = e->IgnoreImplicit()->IgnoreParens();
        CXXOperatorCallExpr *OC = dyn_cast<CXXOperatorCallExpr>(e);
        if (OC && writeBuf->get(OC->getRParenLoc(), 1) == "]") {
            // got it, wipe away
            writeBuf->replace(SourceRange(OC->getRParenLoc(), OC->getRParenLoc()), " ");
            return true;
        }
    }
    return false;
}

bool TopLevelVisitor::handle_field_with_coordinate_stmt(Stmt *s) {

    // Check first if this is field[c] = ... -stmt

    // assigment through operator=()

    CXXOperatorCallExpr *OP = dyn_cast<CXXOperatorCallExpr>(s);
    if (OP && OP->isAssignmentOp() && handle_field_coordinate_expr(OP->getArg(0))) {

        const char *sp = getOperatorSpelling(OP->getOperator());
        char op = sp[0];
        // operator is = for assign, +-*/ for compound

        field_with_coordinate_assign(OP->getArg(0)->IgnoreImplicit(),
                                     OP->getArg(1)->IgnoreImplicit(), OP->getOperatorLoc(), op);

        return true;
    }

    // check also Field<double> or some other non-class assign
    BinaryOperator *BO = dyn_cast<BinaryOperator>(s);
    if (BO && BO->isAssignmentOp() && handle_field_coordinate_expr(BO->getLHS())) {
        char op;
        if (BO->isCompoundAssignmentOp()) {
            op = BO->getOpcodeStr().str()[0];
            if (op != '+' && op != '-' && op != '*' && op != '/') {
                reportDiag(DiagnosticsEngine::Level::Error, BO->getOperatorLoc(),
                           "only operators =, +=, -=, *=, /= allowed here");
                return false;
            }
        } else
            op = '=';

        field_with_coordinate_assign(BO->getLHS()->IgnoreImplicit(), BO->getRHS()->IgnoreImplicit(),
                                     BO->getOperatorLoc(), op);

        return true;
    }

    // Check also field a[]++ and --

    Expr *arg;
    bool is_decrement, is_prefix;
    SourceLocation sl;
    if (is_increment_expr(s, &arg, &is_decrement, &is_prefix, &sl) &&
        handle_field_coordinate_expr(arg)) {

        // operators: ++f : 'A' , f++ : 'a' , --f : 'S' , f-- : 's'
        char op;
        if (is_decrement && is_prefix)
            op = 'S';
        else if (is_decrement)
            op = 's';
        else if (is_prefix)
            op = 'A';
        else
            op = 'a';

        field_with_coordinate_assign(arg->IgnoreImplicit(), nullptr, sl, op);

        return true;
    }

    // Handle now just field[coord] -expressions, these are not assignments.
    // If assginment was previously seen, the expr has been handled already

    Expr *E = dyn_cast<Expr>(s);
    if (E && handle_field_coordinate_expr(E)) {
        field_with_coordinate_read(E);
        return true;
    }

    return false;
}

void TopLevelVisitor::field_with_coordinate_assign(Expr *lhs, Expr *rhs, SourceLocation oploc,
                                                   char op) {

    // lhs is field[par] -expr - we know here that arg is of the
    // right type, so this should succeed

    lhs = lhs->IgnoreImplicit();
    if (isa<ParenExpr>(lhs)) {
        reportDiag(DiagnosticsEngine::Level::Error, lhs->getSourceRange().getBegin(),
                   "parenthesis not allowed here");
        return;
    }

    CXXOperatorCallExpr *OC = dyn_cast<CXXOperatorCallExpr>(lhs);

    assert(OC && "Not [] operator!");

    if (rhs != nullptr) {
        // now assignment op branch

        if (writeBuf->get(oploc, 1) == ",")
            return; // this has already been changed

        // now change = -> ,
        if (op == '=') {
            writeBuf->replace(SourceRange(oploc, oploc), ",");
        } else {
            writeBuf->replace(SourceRange(oploc, oploc.getLocWithOffset(1)), ",");
        }

    } else {
        // now ++ or --

        if (writeBuf->get(oploc, 1) == " ")
            return; // taken care of

        // blank operator
        writeBuf->replace(SourceRange(oploc, oploc.getLocWithOffset(1)), " ");
    }

    // Remove ]   -- ALREADY REMOVED
    // writeBuf->remove(SourceRange(OC->getRParenLoc(), OC->getRParenLoc()));
    // find [ and insert method call
    SourceLocation sl = OC->getArg(1)->getBeginLoc();
    while (sl.isValid() && getChar(sl) != '[')
        sl = sl.getLocWithOffset(-1);

    std::string call;
    switch (op) {
    case '=':
        call = ".set_element(";
        break;
    case '+':
        call = ".compound_add_element(";
        break;
    case '-':
        call = ".compound_sub_element(";
        break;
    case '*':
        call = ".compound_mul_element(";
        break;
    case '/':
        call = ".compound_div_element(";
        break;

    // and ++ / --
    case 'a':
        call = ".increment_postfix_element(";
        break;
    case 'A':
        call = ".increment_prefix_element(";
        break;
    case 's':
        call = ".decrement_postfix_element(";
        break;
    case 'S':
        call = ".decrement_prefix_element(";
        break;
    }
    writeBuf->replace(SourceRange(sl, sl), call);
    // and insert closing )
    SourceRange sr;
    if (rhs != nullptr) {
        rhs = rhs->IgnoreImplicit()->IgnoreParens();
        sr = rhs->getSourceRange();
    } else
        sr = lhs->getSourceRange();

    sl = getSourceLocationAtEndOfRange(get_real_range(sr));
    sl = sl.getLocWithOffset(1);
    writeBuf->insert(sl, ")", true);
}


void TopLevelVisitor::field_with_coordinate_read(Expr *E) {

    // expr is field[par] -expr - we know here that arg is of the
    // right type, so this succeeds
    E = E->IgnoreImplicit()->IgnoreParens();
    CXXOperatorCallExpr *OC = dyn_cast<CXXOperatorCallExpr>(E);

    assert(OC && "Not [] operator!");

    // Replace ] with )
    writeBuf->replace(SourceRange(OC->getRParenLoc(), OC->getRParenLoc()), ")");
    // find [ and insert method call
    SourceLocation sl = OC->getArg(1)->getBeginLoc();
    while (sl.isValid() && getChar(sl) != '[')
        sl = sl.getLocWithOffset(-1);
    writeBuf->replace(SourceRange(sl, sl), ".get_element(");
}

////////////////////////////////////////////////////////////////////////
/// This is visited for every function declaration and specialization
/// (either function specialization or template class method specialization)
/// If needed, specializations are "rewritten" open
////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::VisitFunctionDecl(FunctionDecl *f) {

    // operate (usually) only non-templated functions and template specializations
    if (has_pragma(f, pragma_hila::AST_DUMP))
        ast_dump(f);


    if (has_pragma(f, pragma_hila::LOOP_FUNCTION)) {
        // This function can be called from a loop,
        // mark as noticed -- note that we do not have call arguments
        loop_function_check(f);
    }

    // llvm::errs() << "Function " << f->getNameInfo().getName() << "\n";

    check_rng_of_function_definition(f);

    // Field functions are rewritten in place, see field_function.cpp.  Templates are
    // rewritten when called in a loop, non-templates always (the original body
    // would not link)
    if (is_field_function(f)) {
        if (f->isThisDeclarationADefinition() && f->hasBody() &&
            f->getTemplatedKind() == FunctionDecl::TemplatedKind::TK_NonTemplate)
            get_field_function(f);
        parsing_state.skip_children = 1;
        return true;
    }

    if (f->isThisDeclarationADefinition() && f->hasBody()) {

        // llvm::errs() << "LOOKING AT FUNC " << f->getQualifiedNameAsString() << " on
        // line "
        //              << srcMgr.getSpellingLineNumber(f->getBeginLoc()) << " file "
        //              << srcMgr.getFilename( f->getBeginLoc() ) << '\n';

        global.currentFunctionDecl = f;

        Stmt *FuncBody = f->getBody();

        // Type name as string
        std::string TypeStr = f->getReturnType().getAsString();

        // Function name
        std::string FuncName = f->getNameInfo().getName().getAsString();

        // llvm::errs() << " - Function "<< FuncName << "\n";

        // if (does_function_contain_field_access(f)) {
        //   loop_callable = false;
        // }

        switch (f->getTemplatedKind()) {
        case FunctionDecl::TemplatedKind::TK_NonTemplate:
            // Normal, non-templated class method -- nothing here

            if (f->isCXXClassMember()) {
                CXXMethodDecl *method = dyn_cast<CXXMethodDecl>(f);
                CXXRecordDecl *parent = method->getParent();
                if (parent->isTemplated()) {
                    if (does_function_contain_field_access(f)) {
                        // Skip children here. Loops in the template may be
                        // incorrect before they are specialized
                        parsing_state.skip_children = 1;
                    }
                }
            }
            break;

        case FunctionDecl::TemplatedKind::TK_FunctionTemplate:
            // not descent inside templates
            parsing_state.skip_children = 1;
            break;

            // do all specializations here: either direct function template,
            // specialized through class template, or specialized
            // because it's a base class function specialized by derived class

        case FunctionDecl::TemplatedKind::TK_FunctionTemplateSpecialization:
        case FunctionDecl::TemplatedKind::TK_MemberSpecialization:
        case FunctionDecl::TemplatedKind::TK_DependentFunctionTemplateSpecialization:

            if (does_function_contain_field_access(f)) {
                if (!(f->getTemplateSpecializationKind() ==
                      TemplateSpecializationKind::TSK_ExplicitSpecialization)) {
                    specialize_function_or_method(f);
                } else {
                    llvm::errs() << " **** INFO: Function " << FuncName
                                 << " is explicit specialization, not specializing further\n";
                }
            } else {
                parsing_state.skip_children = 1; // no reason to look at it further
            }
            break;

        default:
            // do nothing
            break;
        }

        SourceLocation ST = f->getSourceRange().getBegin();
        global.location.function = ST;

        if (cmdline::funcinfo) {
            // Add comment before
            std::stringstream SSBefore;
            SSBefore << "// hilapp info:\n"
                     << "//   begin function " << FuncName << " returning " << TypeStr << '\n'
                     << "//   of template type " << print_TemplatedKind(f->getTemplatedKind())
                     << '\n';
            writeBuf->insert(ST, SSBefore.str(), true, true);
        }
    }


    // else if (!f->is()) {

    //     auto * def = f->getDefinition();
    //     prototype_vector.push_back({f, def, 0});

    //     llvm::errs() << "*** GOT PROTO # " << prototype_vector.size() << ": " <<
    //     f->getNameAsString(); SourceRange sr = f->getSourceRange(); unsigned linenumber =
    //     srcMgr.getSpellingLineNumber(sr.getBegin()); std::string name =
    //     srcMgr.getFilename(sr.getBegin()).str(); llvm::errs() << "   -- on line " <<
    //     linenumber
    //     << "   file " << name << '\n';


    // }


    return true;
}

////////////////////////////////////////////////////////////////////////
/// Check RNG use of a function defined in this file which can be called from
/// other files.  hilapp sees only one file at a time, so other files rely on
/// '#pragma hila contains_rng' in the declaration.
///  - loop_function using RNG without contains_rng is an error
///  - a function not using RNG defines a symbol for the link-time check, see
///    state::rng_check_defs
////////////////////////////////////////////////////////////////////////

void TopLevelVisitor::check_rng_of_function_definition(FunctionDecl *f) {

    if (!f->isThisDeclarationADefinition() || !f->hasBody() ||
        !srcMgr.isInMainFile(f->getLocation()) || !is_rng_link_check_candidate(f))
        return;

    bool is_loop_function = has_pragma(f, pragma_hila::LOOP_FUNCTION);
    bool has_rng_pragma = has_pragma(f, pragma_hila::CONTAINS_RNG);

    // for loop functions check also calls to functions defined in other files
    bool has_rng = has_rng_pragma || contains_random(f->getBody(), is_loop_function);

    if (has_rng && !has_rng_pragma && is_loop_function) {
        reportDiag(DiagnosticsEngine::Level::Error, f->getLocation(),
                   "loop function '%0' uses random numbers, but it is not declared with "
                   "'#pragma hila contains_rng'. Use '#pragma hila loop_function contains_rng' "
                   "here and in the declarations of '%0' in other files",
                   f->getQualifiedNameAsString().c_str());
    }

    if (!has_rng)
        state::rng_check_defs.insert(rng_link_check_symbol(f));
}

////////////////////////////////////////////////////////////////////////
/// And do the visit for constructors too - used here just for flag
////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::VisitCXXConstructorDecl(CXXConstructorDecl *c) {

    if (has_pragma(c, pragma_hila::LOOP_FUNCTION)) {
        // This function can be called from a loop,
        // mark as noticed -- note that we do not have call arguments
        loop_function_check(c);
    }
    return true;
}

////////////////////////////////////////////////////////////////////////////
/// This does the heavy lifting of specializing function templates and
/// methods defined within template classes.  This is needed if there are
/// site loops within the functions
////////////////////////////////////////////////////////////////////////////

void TopLevelVisitor::specialize_function_or_method(FunctionDecl *f) {
    // This handles all functions and methods. Parent is non-null for methods,
    // and then is_static gives the static flag

    bool is_static = false;
    CXXRecordDecl *parent = nullptr;

    /* Check if the function is a class method */
    if (f->isCXXClassMember()) {
        // method is defined inside template class.  Could be a chain of classes!
        CXXMethodDecl *method = dyn_cast<CXXMethodDecl>(f);
        parent = method->getParent();
        is_static = method->isStatic();
    }

    srcBuf *writeBuf_saved = writeBuf;
    srcBuf funcBuf(&TheRewriter, f);
    writeBuf = &funcBuf;

    std::vector<std::string> par, arg;

    // llvm::errs() << "funcBuffer:\n" << funcBuf.dump() << '\n';

    // cannot rely on getReturnTypeSourceRange() for methods.  Let us not even try,
    // change the whole method here

    bool is_templated_func =
        (f->getTemplatedKind() == FunctionDecl::TemplatedKind::TK_FunctionTemplateSpecialization);

    int ntemplates = 0;
    std::string template_args = "";
    std::vector<const TemplateArgument *> typeargs = {};

    if (is_templated_func) {
        // Get here the template param->arg mapping for func template
        auto tal = f->getTemplateSpecializationArgs();
        auto tpl = f->getPrimaryTemplate()->getTemplateParameters();
        assert(tal && tpl && tal->size() == tpl->size() && "Method template par/arg error");

        make_mapping_lists(tpl, *tal, par, arg, typeargs, &template_args);
        ntemplates = 1;

        // SourceLocation sl = f->getPointOfInstantiation();
        // llvm::errs() << "Function " << f->getNameAsString() << " instantiated line "
        //              << srcMgr.getSpellingLineNumber(sl) << " file "
        //              << srcMgr.getFilename(f->getBeginLoc()) << '\n';
    }

    // Get template mapping for classes
    // parent is from: CXXRecordDecl * parent = method->getParent();
    if (parent)
        ntemplates += get_param_substitution_list(parent, par, arg, typeargs);

    // llvm::errs() << "Num nesting templates " << ntemplates << '\n';
    // llvm::errs() << "Specializing function " << f->getQualifiedNameAsString()
    //              << " template args: " << template_args << '\n';

    funcBuf.replace_tokens(f->getSourceRange(), par, arg);

    // Check real parameters: default values must be removed, i.e. remove "= value"
    for (unsigned i = 0; i < f->getNumParams(); i++) {
        ParmVarDecl *pvd = f->getParamDecl(i);
        if (pvd->hasDefaultArg() && !pvd->hasInheritedDefaultArg()) {
            // llvm::errs() << "Default arg! " << get_stmt_str(pvd->getDefaultArg())
            //              << " func " << f->getNameAsString() << '\n';

            SourceRange sr = pvd->getDefaultArgRange();

            // If there is a prototype, and the def. parameter is there, it is before in
            // translationunit and nothing needs to be done
            if (srcMgr.isBeforeInTranslationUnit(f->getSourceRange().getBegin(), sr.getBegin())) {

                // funcBuf.dump();

                // if default arg is macro, need to read the immediate range
                if (sr.getBegin().isMacroID()) {
                    CharSourceRange CSR =
                        TheRewriter.getSourceMgr().getImmediateExpansionRange(sr.getBegin());
                    sr = CSR.getAsRange();
                }

                SourceLocation b = sr.getBegin();
                SourceLocation m = pvd->getSourceRange().getBegin();

                while (funcBuf.get(b, 1) != "=" && b > m) {
                    b = b.getLocWithOffset(-1);
                }

                sr.setBegin(b);
                funcBuf.remove(sr);
            }
        }
    }


    // if we have special function do not try to explicitly specialize the name
    bool is_special = false;
    if (isa<CXXConstructorDecl>(f) || isa<CXXConversionDecl>(f) || isa<CXXDestructorDecl>(f)) {
        template_args.clear();
        is_special = true;
    }

    // Careful here: for functions which have been declared first, defined later,
    // getNameInfo().getsourceRange() points to the declaration. Thus, it is not in the
    // range of this function definition.
    // TODO: Use this fact to generate specialization declarations?

    SourceRange sr = f->getNameInfo().getSourceRange();

    if (funcBuf.is_in_range(sr)) {
        // remove all to the end of the name
        funcBuf.remove(0, funcBuf.get_index(sr.getBegin()));
        funcBuf.remove(sr);

    } else {

        // now we have to hunt for the function name
        int l = funcBuf.find_original(0, '(');

        // location of first paren - function name should be just before this, right?
        // TODO: what happens with possible keywords with parens, or macro definitions?
        // There could be template arguments after this, but the parameters
        // (template_args) above should take care of this, so kill all
        if (l > 0) {
            // llvm::errs() << "Searching name " << f->getNameAsString() << '\n';
            int j = funcBuf.find_original_word(0, f->getNameAsString());
            if (j < 0 || j > l)
                l = -1; // name not found
        }
        if (l < 0) {
            reportDiag(DiagnosticsEngine::Level::Fatal, f->getSourceRange().getBegin(),
                       "internal error: Could not locate function name");
            exit(1);
        }
        funcBuf.remove(0, l - 1);
    }

    // FInally produce the function return type and full name + possible templ. args.

    // put right return type and function name
    funcBuf.insert(0, qualified_name(f) + template_args, true, true);
    if (!is_special) {
        // Declarations with a trailing return type behave weirdly, they have empty
        // ReturnTypeSourceRange, but the getDeclaredReturnType is the explicit return
        // type.

        if (f->getReturnType().getAsString() == "void") {
            funcBuf.insert(0, " void ", true, true);
        } else if (TheRewriter.getRewrittenText(f->getReturnTypeSourceRange()) == "") {
            // So this one has a trailing return type. Just add auto.
            funcBuf.insert(0, " auto ", true, true);
        } else {
            // Normal case, just add the declared return type.
            // fully qualified: the specialization may be outside the namespace where the
            // type names are visible
            funcBuf.insert(
                0,
                TypeName::getFullyQualifiedName(f->getDeclaredReturnType(), *Context, PP_full) +
                    " ",
                true, true);
        }
    }

    // remove "static" if it is so specified in methods - not needed now
    // if (is_static) {
    //   funcBuf.replace_token(0,
    //                         funcBuf.get_index(f->getNameInfo().getSourceRange().getBegin()),
    //                         "static","");
    // }

    if (!f->isInlineSpecified())
        funcBuf.insert(0, "inline ", true, true);

    for (int i = 0; i < ntemplates; i++) {
        funcBuf.insert(0, "template <>\n", true, true);
    }

    // Insertion point for the specialization:  it seems that the template
    // specialization "source" is the 1st declaration.  We want to go after

    // pre and post close and reopen namespaces, if the insertion point is within a namespace
    std::string spec_pre, spec_post;
    SourceLocation insertion_point =
        spec_insertion_point(spec_pre, spec_post, typeargs, global.location.bot, f);

    SourceRange decl_sr = get_func_decl_range(f);

    // inserted before the kernels generated below - inserts at the same location are appended
    if (!spec_pre.empty())
        get_file_srcBuf(insertion_point)->insert(insertion_point, spec_pre, false, false);

    // Now we should write the spec here

    // llvm::errs() << "new func:\n" << funcBuf.dump() <<'\n';
    // visit the body
    SourceLocation save_kernel = global.location.kernels;
    global.location.kernels = insertion_point;

    TraverseStmt(f->getBody());

    // llvm::errs() << "new func again:\n" << funcBuf.dump() <<'\n';

    // insert after the current toplevedecl
    std::stringstream sb;
    sb << "\n\n// ++++++++ hilapp generated function/method specialization\n"
       << funcBuf.dump() << "\n// ++++++++\n\n"
       << spec_post;

    // buffer is not necessarily in toplevelBuf, so:

    srcBuf *filebuf = get_file_srcBuf(insertion_point);
    filebuf->insert(insertion_point, sb.str(), false, true);

    global.location.kernels = save_kernel;


    writeBuf = writeBuf_saved;
    funcBuf.clear();
    // don't descend again
    parsing_state.skip_children = 1;
}

////////////////////////////////////////////////////////////////////////////////////////
// locate range of specialization "template< ..> .. func<...>( ... )"
// tf is ptr to template, and f to instantiated function

SourceRange TopLevelVisitor::get_func_decl_range(FunctionDecl *f) {

    if (f->hasBody()) {
        SourceLocation a = f->getSourceRange().getBegin();
        SourceLocation b = f->getBody()->getSourceRange().getBegin();

        while (srcMgr.getFileOffset(b) >= srcMgr.getFileOffset(a)) {
            b = b.getLocWithOffset(-1);
            const char *p = srcMgr.getCharacterData(b);
            if (!std::isspace(*p))
                break;
        }
        SourceRange r(a, b);
        return r;
    }

    return f->getSourceRange();
}

////////////////////////////////////////////////////////////////////////////
/// Class template visitor: we check this because we track field and field_storage
/// specializations (not really needed?)
////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::VisitClassTemplateDecl(ClassTemplateDecl *D) {

    // go through with real definitions or as a part of chain
    if (D->isThisDeclarationADefinition()) { // } || state::class_level > 0) {

        // insertion pt for specializations
        //     if (state::class_level == 1) {
        //       global.location.spec_insert =
        //       findChar(D->getSourceRange().getEnd(),'\n');
        //     }

        const TemplateParameterList *tplp = D->getTemplateParameters();
        // save template params in a list, for templates within templates .... ugh!
        // global.class_templ_params.push_back( tplp );

        // this block for debugging
        if (cmdline::funcinfo) {
            std::stringstream SSBefore;
            SSBefore << "// hilapp info:\n"
                     << "//   Begin template class " << D->getNameAsString()
                     << " with template params\n//    ";
            for (unsigned i = 0; i < tplp->size(); i++)
                SSBefore << tplp->getParam(i)->getNameAsString() << " ";
            SourceLocation ST = D->getSourceRange().getBegin();
            SSBefore << '\n';

            writeBuf->insert(ST, SSBefore.str(), true, true);
        }
        // end block

        // global.in_class_template = true;
        // Should go through the template in order to find function templates...
        // Comment out now, let roll through "naturally".
        // TraverseDecl(D->getTemplatedDecl());

        if (D->getNameAsString() == "Field") {
            handle_field_specializations(D);
        }
        if (D->getQualifiedNameAsString() == "hila::default_boundary_condition") {
            default_bc_template = D;
        }
        // global.in_class_template = false;

        // Now do traverse the template naturally
        // state::skip_children = 1;
    }

    return true;
}

/////////////////////////////////////////////////////////////////////////////////////
/// Also find the 'ast dump' pragma
/// And the declarations of hila::global<> -variables
/////////////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::VisitDecl(Decl *D) {

    if (parsing_state.ast_depth == 1 && has_pragma(D, pragma_hila::AST_DUMP)) {
        ast_dump(D);
    }

    // handle hila::global declarations
    handle_global_var_decl(D);

    return true;
}

/////////////////////////////////////////////////////////////////////////////////////
/// global var decls
/////////////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::handle_global_var_decl(Decl *D) {

    // Did we find hila::global ?
    if (auto *VD = dyn_cast<VarDecl>(D)) {
        std::string typ = VD->getType().getUnqualifiedType().getCanonicalType().getAsString(PP);
        if (typ.find("hila::global<") != std::string::npos) {

            if (!VD->isFileVarDecl()) {
                reportDiag(DiagnosticsEngine::Level::Error, D->getSourceRange().getBegin(),
                           "hila::global<> -declarations are possible only in file scope");
                return true;
            }

            if (target.kernelize) {
                // now insert device __constant__ variable declaration

                SourceRange sr = D->getSourceRange();
                sr = get_real_range(sr); // if there are macros...

                auto dev_varname = generate_constant_var_name(VD);

                std::stringstream cdecl, vardecl;
                cdecl << "\n// ===================== hilapp: global variable "
                      << VD->getQualifiedNameAsString() << '\n';
                cdecl << "// create unique type for specialization\n";

                auto customtype = "TYPE_" + dev_varname;

                // create unique typedef
                cdecl << "struct " << customtype << " {};\n";

                // Device memory of the variable: __constant__ if marked with
                // #pragma hila constant_memory (system globals, all defined in hila_gpu.cpp), or
                // if GPU_GLOBALS_IN_CONSTANT_MEMORY is defined.  Otherwise __device__: the device
                // linker does not always lay out __constant__ variables of several files correctly
                static int globals_in_constant = -1;
                if (globals_in_constant < 0)
                    globals_in_constant = is_macro_defined("GPU_GLOBALS_IN_CONSTANT_MEMORY");
                // the pragma is on the line before the declaration; the declaration may begin
                // with a macro expanding to nothing (e.g. HILA_GPU_EXTERN), so look from the
                // first non-blank character of the line
                SourceLocation line_start = srcMgr.getExpansionLoc(D->getBeginLoc());
                while (line_start.isValid() && srcMgr.getFileOffset(line_start) > 0 &&
                       getChar(line_start.getLocWithOffset(-1)) != '\n')
                    line_start = line_start.getLocWithOffset(-1);
                while (line_start.isValid() && std::isspace(getChar(line_start)) &&
                       getChar(line_start) != '\n')
                    line_start = line_start.getLocWithOffset(1);

                if (globals_in_constant || has_pragma(line_start, pragma_hila::CONSTANT_MEMORY))
                    cdecl << "__constant__ ";
                else
                    cdecl << "__device__ ";

                vardecl << "\n// custom global declaration\n";

                // The device var is never static: static __constant__ does not work with
                // relocatable device code.  For non-visible globals the name is unique to
                // the file instead, see generate_constant_var_name()
                auto storageclass = VD->getStorageClass();
                if (storageclass == StorageClass::SC_Extern) {
                    cdecl << "extern ";
                    vardecl << "extern ";
                }
                if (storageclass == StorageClass::SC_Static) {
                    vardecl << "static ";
                }

                int a = typ.find("<");
                int b = typ.rfind(">");
                if (b == std::string::npos) {
                    llvm::errs() << "hilapp: error in global variable type scan, should never "
                                    "happen..\n";
                    llvm::errs() << " on " << sr.printToString(srcMgr) << '\n';
                    exit(1);
                }

                auto vartype = typ.substr(a + 1, b - a - 1);

                cdecl << vartype << ' ' << dev_varname << ";\n";

                // finally, create custom copy function - member specialization
                cdecl << "\n// specialized copy_to_device() function\n";
                cdecl << "template <>\n";
                cdecl << "inline void hila::global<" << vartype << ", " << customtype
                      << ">::copy_to_device() const {\n";
                cdecl << "gpuMemcpyToSymbol(" << dev_varname << " , &(this->val), sizeof("
                      << vartype << "), 0, gpuMemcpyHostToDevice);\n";
                cdecl << "}\n\n";

                // // and custom value function
                // cdecl << "\n// specialized () operator\n";
                // cdecl << "template <>\n";
                // cdecl << "__device__ __host__ inline const " << vartype << "& hila::global<"
                //       << vartype << ", " << customtype << ">::operator()() const {\n";
                // cdecl << "#ifdef _GPU_DEVICE_COMPILE_\n";
                // cdecl << "return " + dev_varname + ";\n";
                // cdecl << "#else\n";
                // cdecl << "return this->val;\n";
                // cdecl << "#endif\n";
                // cdecl << "}\n";

                cdecl << "// ======================\n\n";

                //  custom global var def

                vardecl << "hila::global<" << vartype << ", " << customtype << "> "
                        << VD->getNameAsString() << ";\n\n";


                // get source buffer
                srcBuf *sb = get_file_srcBuf(sr.getEnd());

                // Find the range of the vardecl including the trailing ;
                int endloc = sb->find_original(sr.getEnd(), ';');
                int beginloc = sb->get_index(sr.getBegin());

                if (!sb->is_edited(beginloc)) {
                    sb->comment_range(beginloc, endloc);
                }

                // insert the new vardecl
                sb->insert(beginloc, vardecl.str(), true, false);

                // and insert the device var decl
                SourceLocation sl;
                if (global.namespace_level > 0) {
                    // within namespace, insert before namespace definition
                    sl = global.namespace_range.getBegin();
                } else {
                    sl = sr.getBegin();
                }

                sb->insert(sl, cdecl.str(), true, false);
            }
        }
    }

    return true;
}

/////////////////////////////////////////////////////////////////////////////////////
/// THis is just to enable ast dump
/////////////////////////////////////////////////////////////////////////////////////

bool TopLevelVisitor::VisitType(Type *T) {

    auto *recdecl = T->getAsCXXRecordDecl();
    if (recdecl != nullptr) {
        if (has_pragma(recdecl->getInnerLocStart(), pragma_hila::AST_DUMP)) {
            ast_dump_header("type", recdecl->getInnerLocStart(), false);
            recdecl->dumpColor();
        }
    }
    return true;
}

/////////////////////////////////////////////////////////////////////////////////
/// Check that all template specialization type arguments are defined at the point
/// where the specialization is inserted
///
/// Determine that the candidate insertion point is OK, if not, make new
/// Also do the "kernel insertion point" at the same time, from the default one
///
/////////////////////////////////////////////////////////////////////////////////

/// Explicit specialization hila::default_boundary_condition<t> located after ip, or nullptr
static const RecordDecl *default_bc_specialization_after(QualType t, SourceLocation ip,
                                                         ASTContext *Context,
                                                         SourceManager &srcMgr) {
    if (default_bc_template == nullptr)
        return nullptr;
    for (auto *spec : default_bc_template->specializations()) {
        if (!spec->isExplicitSpecialization())
            continue;
        const TemplateArgumentList &args = spec->getTemplateArgs();
        if (args.size() < 1 || args.get(0).getKind() != TemplateArgument::Type)
            continue;
        if (Context->hasSameType(args.get(0).getAsType(), t) &&
            srcMgr.isBeforeInTranslationUnit(ip, spec->getSourceRange().getBegin()))
            return spec;
    }
    return nullptr;
}

/// True if location sl is inside a "#ifdef HILAPP" (or "#if defined(HILAPP)") block, i.e. the
/// code is seen only by hilapp and removed when the output is compiled.  Scans the
/// preprocessor conditionals of the file up to sl.
static bool is_in_hilapp_only_block(SourceLocation sl, SourceManager &SM) {
    sl = SM.getExpansionLoc(sl);
    if (sl.isInvalid())
        return false;
    bool invalid = false;
    llvm::StringRef buf = SM.getBufferData(SM.getFileID(sl), &invalid);
    if (invalid)
        return false;
    const std::string text = buf.str();
    const size_t end = SM.getFileOffset(sl);

    auto starts = [](const std::string &s, const char *w) { return s.rfind(w, 0) == 0; };
    auto trim = [](std::string s) {
        size_t a = s.find_first_not_of(" \t");
        if (a == std::string::npos)
            return std::string();
        size_t b = s.find_last_not_of(" \t\r");
        return s.substr(a, b - a + 1);
    };

    std::vector<bool> open; // stack of open conditionals: true if the HILAPP-only branch
    size_t pos = 0;
    while (pos < end && pos < text.size()) {
        size_t eol = text.find('\n', pos);
        if (eol == std::string::npos)
            eol = text.size();
        std::string line = trim(text.substr(pos, eol - pos));
        pos = eol + 1;
        if (line.empty() || line[0] != '#')
            continue;
        std::string d = trim(line.substr(1));
        if (starts(d, "ifdef")) {
            std::string m = trim(d.substr(5));
            open.push_back(m == "HILAPP" || starts(m, "HILAPP ") || starts(m, "HILAPP/"));
        } else if (starts(d, "ifndef")) {
            open.push_back(false);
        } else if (starts(d, "if")) {
            std::string c = trim(d.substr(2));
            bool h = (starts(c, "defined(HILAPP)") || starts(c, "defined HILAPP")) &&
                     c.find("||") == std::string::npos;
            open.push_back(h);
        } else if (starts(d, "else") || starts(d, "elif")) {
            if (!open.empty())
                open.back() = false;
        } else if (starts(d, "endif")) {
            if (!open.empty())
                open.pop_back();
        }
    }
    for (bool b : open)
        if (b)
            return true;
    return false;
}

/// Namespaces enclosing declaration D, outermost first.  If lexical, the namespaces where
/// D is written: e.g. "template <> struct hila::X<int> {..};" written in the global scope
/// is semantically in hila but lexically in the global scope
static std::vector<const NamespaceDecl *> enclosing_namespaces(const Decl *D,
                                                               bool lexical = false) {
    std::vector<const NamespaceDecl *> ns;
    for (const DeclContext *DC = lexical ? D->getLexicalDeclContext() : D->getDeclContext();
         DC != nullptr; DC = lexical ? DC->getLexicalParent() : DC->getParent()) {
        if (auto *NSD = dyn_cast<NamespaceDecl>(DC))
            ns.insert(ns.begin(), NSD);
    }
    return ns;
}

static std::string open_namespace(const NamespaceDecl *NSD) {
    std::string s = NSD->isInline() ? "inline namespace " : "namespace ";
    if (!NSD->isAnonymousNamespace())
        s += NSD->getNameAsString() + " ";
    return s + "{\n";
}

SourceLocation
TopLevelVisitor::spec_insertion_point(std::string &pre, std::string &post,
                                      std::vector<const TemplateArgument *> &typeargs,
                                      SourceLocation ip, FunctionDecl *f) {

    pre.clear();
    post.clear();
    // the record which determines the insertion point, if it is moved after it
    const RecordDecl *moved_after = nullptr;

    if (f->hasBody() &&
        srcMgr.isBeforeInTranslationUnit(ip, f->getBody()->getSourceRange().getEnd())) {
        // Now the body definition comes after candidate - make new ip
        // This situation arises if func is declared before definition

        SourceLocation sl;

        if (f->isCXXClassMember()) {

            CXXMethodDecl *md = dyn_cast<CXXMethodDecl>(f);
            // method, look at the encompassing classes

            // find the outermost class decl
            CXXRecordDecl *rd, *parent = dyn_cast<CXXRecordDecl>(md->getParent());

            while ((rd = dyn_cast<CXXRecordDecl>(parent->getParent()))) {
                parent = rd;
            }

            // now parent is the outermost class or function, insertion after the end of
            // it.  For a class template specialization use the definition of the template:
            // the source range of the specialization can come from a declaration without
            // body (e.g. a forward declaration, if the specialization is first named in a
            // template defined before the class)
            const CXXRecordDecl *pdef = parent;
            if (const CXXRecordDecl *pattern = parent->getTemplateInstantiationPattern())
                pdef = pattern;
            sl = pdef->getEndLoc();

            // skip end chars of definition - sl points to }
            bool error = true;

            char c = getChar(sl);
            if (c == '}') {

                // class defn ends at ;  - there may be variables too
                do {
                    sl = getNextLoc(sl);
                    c = getChar(sl);
                } while (sl.isValid() && c != ';');

                if (c == ';') {
                    sl = getNextLoc(sl);
                    error = false;
                }
            }

            if (error) {

                llvm::errs() << "hilapp internal error: confusion in finding end loc of class\n";
                llvm::errs() << " on " << sl.printToString(srcMgr) << " for function "
                             << f->getQualifiedNameAsString() << '\n';
                exit(1);
            }

            // set also the kernel insertion point (if needed at all)
            // global.location.kernels = getSourceLocationAtStartOfDecl(parent);

            // It is still possible that the function is defined further down.
            // If that is the case, we insert the
            // specializaton after it.  Must be at the global level (not within
            // a class).
            if (srcMgr.isBeforeInTranslationUnit(sl, f->getBody()->getSourceRange().getBegin())) {

                sl = f->getBody()->getSourceRange().getEnd();
                sl = getNextLoc(sl); // skip }
            }

        } else {

            // Now "std" function, get the location
            f = f->getDefinition();
            sl = f->getBody()->getSourceRange().getEnd();
            sl = getNextLoc(sl); // skip }

            // and the kernel loc too
            // global.location.kernels = getSourceLocationAtStartOfDecl(f);
        }

        if (sl.isInvalid() ||
            srcMgr.isBeforeInTranslationUnit(sl, f->getBody()->getSourceRange().getBegin())) {

            reportDiag(DiagnosticsEngine::Level::Warning, f->getSourceRange().getBegin(),
                       "hilapp internal error: could not resolve the specialization"
                       " insertion point for function  \'%0\'",
                       f->getQualifiedNameAsString().c_str());
        }

        ip = sl;
    }

    // Check if the template argument types are declared after the insertion point.
    // Not for templates which are seen only by hilapp (inside #ifdef HILAPP, e.g.
    // ensure_unary_minus_is_loop_function()): their specializations must stay in the
    // #ifdef HILAPP block, which is removed from the compiled code
    const FunctionDecl *pattern = f->getTemplateInstantiationPattern();
    if (pattern == nullptr)
        pattern = f;
    const bool hilapp_only = is_in_hilapp_only_block(pattern->getBeginLoc(), srcMgr);

    for (const TemplateArgument *tap : typeargs) {
        if (hilapp_only)
            break;
        // llvm::errs() << " - Checking tp type " << tap->getAsType().getAsString() <<
        // '\n';
        const Type *tp = tap->getAsType().getTypePtrOrNull();
        // Builtins are fine too
        if (tp && !tp->isBuiltinType()) {
            RecordDecl *rd = tp->getAsRecordDecl();
            if (rd && srcMgr.isBeforeInTranslationUnit(ip, rd->getSourceRange().getBegin())) {
                // The type is declared after the candidate insertion point: move it after
                // the type, or after the outermost class containing the type
                while (auto *outer = dyn_cast<RecordDecl>(rd->getDeclContext()))
                    rd = outer;
                // insert right after the ; of the declaration
                ip = getRangeWithSemicolon(rd->getSourceRange()).getEnd().getLocWithOffset(1);
                moved_after = rd;
            }
        }
        if (tp) {
            // The default boundary condition of Field<type> may be given later by an
            // explicit specialization of hila::default_boundary_condition<type>.  Move the
            // insertion point after it.  If the type is Field<T, BC>, check also T.
            QualType qt = tap->getAsType();
            std::vector<QualType> check = {qt};
            if (auto *fspec = field_specialization(qt))
                check.push_back(fspec->getTemplateArgs().get(0).getAsType());
            for (QualType ct : check) {
                if (const RecordDecl *bcs =
                        default_bc_specialization_after(ct, ip, Context, srcMgr)) {
                    ip = getRangeWithSemicolon(bcs->getSourceRange()).getEnd().getLocWithOffset(1);
                    moved_after = bcs;
                }
            }
        }
    }
    // skip to end of line -- is fine here.  If moved after a type, the next line may be
    // another declaration (or end of namespace), insert right after the type instead
    if (moved_after == nullptr)
        ip = findChar(ip, '\n');

    if (moved_after != nullptr) {
        // The specialization must be in the namespace of the function (template), but the
        // insertion point is in the namespace of the type.  Close the namespaces of the type
        // down to the common ones, open those of the function, and reverse after the
        // specialization.
        // the namespaces open at the insertion point: lexical
        auto ns_ip = enclosing_namespaces(moved_after, true);
        auto ns_f = enclosing_namespaces(f->getCanonicalDecl());
        size_t common = 0;
        while (common < ns_ip.size() && common < ns_f.size() &&
               ns_ip[common]->getCanonicalDecl() == ns_f[common]->getCanonicalDecl())
            common++;

        if (ns_ip.size() > common) {
            pre = "\n// hilapp: close namespaces for the specialization below\n";
            for (size_t i = common; i < ns_ip.size(); i++)
                pre += "}\n";
            for (size_t i = common; i < ns_f.size(); i++)
                pre += open_namespace(ns_f[i]);

            for (size_t i = common; i < ns_f.size(); i++)
                post += "}\n";
            post += "// hilapp: reopen namespaces\n";
            for (size_t i = common; i < ns_ip.size(); i++)
                post += open_namespace(ns_ip[i]);
        }
    }

    return ip;
}

////////////////////////////////////////////////////////////////////////////////////
/// Returns the mapping params -> args for class templates, inner first.  Return value
/// is the number of template nestings
////////////////////////////////////////////////////////////////////////////////////

int TopLevelVisitor::get_param_substitution_list(CXXRecordDecl *r, std::vector<std::string> &par,
                                                 std::vector<std::string> &arg,
                                                 std::vector<const TemplateArgument *> &typeargs) {

    if (r == nullptr)
        return 0;

    int level = 0;
    if (r->getTemplateSpecializationKind() ==
        TemplateSpecializationKind::TSK_ImplicitInstantiation) {

        ClassTemplateSpecializationDecl *sp = dyn_cast<ClassTemplateSpecializationDecl>(r);
        if (sp) {

            const TemplateArgumentList &tal = sp->getTemplateArgs();
            assert(tal.size() > 0);

            ClassTemplateDecl *ctd = sp->getSpecializedTemplate();
            TemplateParameterList *tpl = ctd->getTemplateParameters();
            assert(tpl && tpl->size() > 0);

            assert(tal.size() == tpl->size());

            make_mapping_lists(tpl, tal, par, arg, typeargs, nullptr);

            level = 1;
        }
    } else {
        // llvm::errs() << "No specialization of class " << r->getNameAsString() <<
        // '\n';
    }

    auto *parent = r->getParent();
    if (parent) {
        if (CXXRecordDecl *pr = dyn_cast<CXXRecordDecl>(parent))
            return level + get_param_substitution_list(pr, par, arg, typeargs);
    }
    return level;
}

///////////////////////////////////////////////////////////////////////////////////
/// mapping of template params <-> args
///////////////////////////////////////////////////////////////////////////////////

void TopLevelVisitor::make_mapping_lists(const TemplateParameterList *tpl,
                                         const TemplateArgumentList &tal,
                                         std::vector<std::string> &par,
                                         std::vector<std::string> &arg,
                                         std::vector<const TemplateArgument *> &typeargs,
                                         std::string *argset) {

    if (argset)
        *argset = "< ";

    // Get argument strings without class, struct... qualifiers

    for (int i = 0; i < tal.size(); i++) {
        if (argset && i > 0)
            *argset += ", ";
        switch (tal.get(i).getKind()) {
        case TemplateArgument::ArgKind::Type:
            arg.push_back(tal.get(i).getAsType().getAsString(PP_full));
            par.push_back(tpl->getParam(i)->getNameAsString());
            if (argset)
                *argset += arg.back();       // write just added arg
            typeargs.push_back(&tal.get(i)); // save type-type arguments
            break;

        case TemplateArgument::ArgKind::Integral:

#if LLVM_VERSION_MAJOR < 13
            arg.push_back(tal.get(i).getAsIntegral().toString(10));
#else
            arg.push_back(llvm::toString(tal.get(i).getAsIntegral(), 10));
#endif
            // enum-valued argument (e.g. Direction): an int does not match the template
            // parameter, cast it
            if (tal.get(i).getIntegralType()->isEnumeralType())
                arg.back() =
                    "(" + tal.get(i).getIntegralType().getAsString(PP_full) + ")" + arg.back();

            par.push_back(tpl->getParam(i)->getNameAsString());
            if (argset)
                *argset += arg.back();
            break;

        default:
            llvm::errs() << " debug: ignoring template argument of argument kind "
                         << tal.get(i).getKind() << " with parameter "
                         << tpl->getParam(i)->getNameAsString() << '\n';
            exit(1); // Don't know what to do
        }
    }
    if (argset)
        *argset += " >";

    return;
}

/////////////////////////////////////////////////////////////////////////
/// Hook to set the output buffer

void TopLevelVisitor::set_writeBuf(const FileID fid) {
    writeBuf = get_file_buffer(TheRewriter, fid);
    toplevelBuf = writeBuf;
}


/////////////////////////////////////////////////////////////////////////////
/// Deep halo access: parse axis offsets X + k*dir (HALO_DEPTH > 1)
/////////////////////////////////////////////////////////////////////////////

/// value of HALO_DEPTH macro, 1 if deep halo access is not possible on this target
int TopLevelVisitor::halo_depth() {
    static int depth = -1;
    if (depth < 0) {
        depth = 1;
        std::string arg;
        if (is_macro_defined("HALO_DEPTH", &arg) && !target.vectorize && !target.openacc) {
            depth = std::atoi(arg.c_str());
            if (depth < 1)
                depth = 1;
        }
    }
    return depth;
}

static Expr *strip_axis_expr(Expr *e) {
    while (true) {
        e = e->IgnoreParens()->IgnoreImplicit();
        if (auto *ce = dyn_cast<CXXConstructExpr>(e)) {
            if (ce->getNumArgs() == 1) {
                e = ce->getArg(0);
                continue;
            }
        }
        if (auto *fc = dyn_cast<CXXFunctionalCastExpr>(e)) {
            e = fc->getSubExpr();
            continue;
        }
        return e;
    }
}

/// Collect terms (k, Direction expr) of a sum of X, Directions, int*Direction and
/// Direction*int, with + and - (binary and unary).  Return false if something else.
bool TopLevelVisitor::collect_axis_offset_terms(Expr *e, int sign, bool &has_X,
                                                std::vector<std::pair<int, Expr *>> &terms) {
    e = strip_axis_expr(e);
    std::string type = get_expr_type(e);

    if (type == "X_index_type") {
        if (has_X || sign < 0)
            return false;
        has_X = true;
        return true;
    }

    if (auto *op = dyn_cast<CXXOperatorCallExpr>(e)) {
        std::string ops = getOperatorSpelling(op->getOperator());
        int nargs = op->getNumArgs();

        if (ops == "-" && nargs == 1 && type != "Direction") {
            return collect_axis_offset_terms(op->getArg(0), -sign, has_X, terms);
        }
        if ((ops == "+" || ops == "-") && nargs == 2) {
            return collect_axis_offset_terms(op->getArg(0), sign, has_X, terms) &&
                   collect_axis_offset_terms(op->getArg(1), (ops == "+") ? sign : -sign, has_X,
                                             terms);
        }
        if (ops == "*" && nargs == 2) {
            Expr *a = strip_axis_expr(op->getArg(0));
            Expr *b = strip_axis_expr(op->getArg(1));
            if (get_expr_type(a) == "Direction")
                std::swap(a, b);
            if (get_expr_type(b) != "Direction" || !a->isIntegerConstantExpr(*Context))
                return false;
#if defined(__clang_major__) && (__clang_major__ <= 15)
            int k = a->getIntegerConstantExpr(*Context).getValue().getExtValue();
#else
            int k = a->getIntegerConstantExpr(*Context).value().getExtValue();
#endif
            terms.push_back({sign * k, b});
            return true;
        }
    }

    if (type == "Direction") {
        // a Direction-valued expression, incl. -d
        terms.push_back({sign, e});
        return true;
    }

    return false;
}

/// Parse X + k*dir, where all Direction expressions are identical.  dirE gets the
/// Direction expr, k the multiplier (can be negative), atoms all Direction subexpressions
bool TopLevelVisitor::parse_axis_offset(Expr *e, Expr *&dirE, int &k, std::vector<Expr *> &atoms) {
    bool has_X = false;
    std::vector<std::pair<int, Expr *>> terms;
    if (!collect_axis_offset_terms(e, 1, has_X, terms) || !has_X || terms.size() == 0)
        return false;

    dirE = terms[0].second;
    k = 0;
    atoms.clear();
    for (auto &t : terms) {
        if (!is_duplicate_expr(dirE, t.second))
            return false;
        k += t.first;
        atoms.push_back(t.second);
    }
    return true;
}

/// Direction string of a deep halo ref.  in_loop: use names mapped in the loop buffer
std::string TopLevelVisitor::deep_dir_string(const dir_ptr &d, srcBuf &loopBuf, bool in_loop) {
    std::string s;
    if (d.deep_dirExpr == nullptr)
        s = d.deep_dir_str; // constant direction from a field function
    else if (in_loop)
        s = loopBuf.get(d.deep_dirExpr->getSourceRange());
    else
        s = get_stmt_str(d.deep_dirExpr);
    if (d.deep_negate)
        s = "-(" + s + ")";
    return s;
}

/// deep halo gathers before the loop - these are complete before the loop starts
void TopLevelVisitor::generate_deep_gathers(std::stringstream &code) {
    srcBuf dummy;
    for (field_info &l : field_info_list)
        for (dir_ptr &d : l.dir_list)
            if (d.deep_k > 0)
                // a field with a loop local index has a Field variable for each field it can be
                for (const std::string &name : l.outside_loop_names())
                    code << name << ".gather_depth(" << deep_dir_string(d, dummy, false) << ", "
                         << d.deep_k << ");\n";
}

bool TopLevelVisitor::has_deep_refs() {
    for (field_info &l : field_info_list)
        for (dir_ptr &d : l.dir_list)
            if (d.deep_k > 0)
                return true;
    return false;
}
