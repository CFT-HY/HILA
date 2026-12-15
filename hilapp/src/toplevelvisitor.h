#ifndef TOPLEVELVISITOR_H
#define TOPLEVELVISITOR_H

#include <string>
#include <functional>
#include "clang/AST/AST.h"
#include "clang/AST/ASTConsumer.h"
#include "clang/AST/RecursiveASTVisitor.h"
#include "clang/Frontend/ASTConsumers.h"
#include "clang/Tooling/Tooling.h"
#include "clang/Rewrite/Core/Rewriter.h"

#include "srcbuf.h"         //srcbuf class interface
#include "hilapp.h"         //global vars needed
#include "generalvisitor.h" // Definitions for the general visitor case

//////////////////////////////////////////////
/// toplevelvisitor.h : overloaded ASTVisitor for
/// generating code from AST
///
/// Used in:
/// - toplevelvisitor.cpp
/// - loop_function.cpp
/// - codegen.cpp and its derivatives
///
//////////////////////////////////////////////

// a hack to allow for calling of top level functions through a global ptr.

class TopLevelVisitor;
extern TopLevelVisitor *g_TopLevelVisitor;
struct Idx_expr_evaluator;

/// A direction to gather before a site loop, see TopLevelVisitor::gather_directions()
struct gather_dir {
    std::string dir;   // the Direction expression
    std::string guard; // "if (...) " to put before the gather statement, or empty
};

class TopLevelVisitor : public GeneralVisitor, public RecursiveASTVisitor<TopLevelVisitor> {

  private:
    srcBuf *writeBuf;
    srcBuf *toplevelBuf;

    // flags used during AST parsing
    struct {
        unsigned skip_children;   // if > 0 skip children of this ast node
        unsigned scope_level;     // level of variable scoping: {}
        int ast_depth;            // depth of ast nodes within loop body.  ast_depth = 0 at top
                                  // level
        int stmt_sequence;        // sequence number of full statements in loops.  Full stmts
                                  // separated by ;
        bool in_loop_body;        // true if in site loop
        Stmt *current_loop_body;  // ptr to the site loop body or null if not in_loop_body
        bool accept_field_parity; // if parity of loop not resolved yet
        bool loop_function_next;
    } parsing_state;

  public:
    TopLevelVisitor(Rewriter &R, ASTContext *C) : GeneralVisitor(R, C) {
        is_top_level = true;
        g_TopLevelVisitor = this;
    }

    void reset_parsing_state() {
        parsing_state.skip_children = 0;
        parsing_state.scope_level = 0;
        parsing_state.ast_depth = 1;
        parsing_state.stmt_sequence = 0;
        parsing_state.in_loop_body = false;
        parsing_state.current_loop_body = nullptr;
        parsing_state.accept_field_parity = false;
        parsing_state.loop_function_next = false;
    }

    bool shouldVisitTemplateInstantiations() const {
        return true;
    }
    // is false by default, but still goes?

    /// TraverseStmt is called recursively for each level in the AST
    /// We can keep track of the level here
    bool TraverseStmt(Stmt *S);

    /// TraverseDecl is called recursively for each declaration in the AST
    /// We can keep track of the level here
    bool TraverseDecl(Decl *S);

    /// VisitStmt is called for each statement in AST.  Thus, when traversing the
    /// AST or part of it we always start from here
    bool VisitStmt(Stmt *s);

    bool VisitVarDecl(VarDecl *var);

    bool VisitDecl(Decl *D);
    bool VisitType(Type *T);

    /// Visit function declarations
    bool VisitFunctionDecl(FunctionDecl *f);

    /// same with constructor
    bool VisitCXXConstructorDecl(CXXConstructorDecl *c);

    /// typealiases are used to determine if class is vectorizable
    bool VisitTypeAliasDecl(TypeAliasDecl *ta);

    /// true if function contains parity loop
    bool does_function_contain_field_access(FunctionDecl *f);

    /// check if there's field reference in the Expr.
    bool does_expr_contain_field(Expr *E);

    /// same for function templates
    // bool VisitFunctionTemplateDecl(FunctionTemplateDecl *tf);

    void specialize_function_or_method(FunctionDecl *f);

    int get_param_substitution_list(CXXRecordDecl *r, std::vector<std::string> &par,
                                    std::vector<std::string> &arg,
                                    std::vector<const TemplateArgument *> &typeargs);

    void make_mapping_lists(const TemplateParameterList *tpl, const TemplateArgumentList &tal,
                            std::vector<std::string> &par, std::vector<std::string> &arg,
                            std::vector<const TemplateArgument *> &typeargs, std::string *al);

    SourceLocation spec_insertion_point(std::string &pre, std::string &post,
                                        std::vector<const TemplateArgument *> &typeargs,
                                        SourceLocation ip, FunctionDecl *f);

    // bool VisitCXXRecordDecl( CXXRecordDecl * D);

    /// and a hook for getting templated class template params
    bool VisitClassTemplateDecl(ClassTemplateDecl *D);

    /// handle the templated class specializations
    // int handle_class_specializations(ClassTemplateDecl *D);

    /// special handler for Field<>
    int handle_field_specializations(ClassTemplateDecl *D);

    // void check_allowed_assignment(Stmt *s);

    bool analyse_loop_local_field_refs(Stmt *loop_body);
    std::vector<std::pair<const VarDecl *, int64_t>>
    find_loop_params(Stmt *loop_body, const Idx_expr_evaluator &evaluator);
    void evaluate_loop_params(Stmt *loop_body, Idx_expr_evaluator &evaluator);
    int number_of_directions();
    bool check_loop_local_ref_bounds(const field_info &l);
    std::optional<std::vector<gather_dir>> gather_directions(const field_info &l,
                                                             const std::string &name);
    std::string loop_param_bit_decl();
    bool check_field_ref_list();
    bool is_assignment_value_unused(Stmt *s);
    bool field_direct_write(const field_info &l);

    void check_var_info_list();

    /// Parse X + k*dir -type axis offset, see toplevelvisitor.cpp
    bool parse_axis_offset(Expr *e, Expr *&dirE, int &k, std::vector<Expr *> &atoms);
    bool collect_axis_offset_terms(Expr *e, int sign, bool &has_X,
                                   std::vector<std::pair<int, Expr *>> &terms);
    int halo_depth();

    /// code generation helpers for deep halo access
    std::string deep_dir_string(const dir_ptr &d, srcBuf &loopBuf, bool in_loop);
    void generate_deep_gathers(std::stringstream &code);
    bool has_deep_refs();

    /// neighbour value expression val (X + k*dir) of field l with its b.c. applied
    std::string bc_nb_value(const field_info &l, const std::string &val, const std::string &dir,
                            int k, bool have_site);

    bool handle_field_X_expr(Expr *e, bool &is_assign, bool is_compound, bool is_X,
                             bool is_func_arg = false);

    bool is_array_expr(Expr *E);

    int handle_array_var_ref(ArraySubscriptExpr *E, bool &is_assign, std::string &op);
    int handle_bracket_var_ref(bracket_ref_t &ref, const array_ref::reftype typ, bool &is_assign,
                               std::string &assignop);

    bool is_vector_reference(Stmt *s);

    bool handle_constexpr_if(Stmt *s);

    bool is_onsites(Stmt *s);

    bool handle_vector_reference(Stmt *s, bool &is_assign, std::string &assignop, Stmt *assingstmt);

    bool is_select_stmt(Stmt *s, Expr **value_expr);

    bool handle_constant_ref(Expr *E);

    /// Check that the addressof-operators and reference vars are OK
    void check_addrofops_and_refs(Stmt *S);

    // void handle_function_call_in_loop(Stmt * s, bool is_assignment, bool is_compund);
    void handle_function_call_in_loop(Stmt *s, bool is_assign = false);

    bool loop_constant_function_call(Stmt *s);

    void handle_member_call_in_loop(Stmt *s);

    void handle_loop_const_expr_ref(Expr *E, bool is_assign = false, std::string assignop = "");

    bool loop_function_check(Decl *fd);
    void check_rng_of_function_definition(FunctionDecl *f);

    void visit_loop_function_decl(Decl *d);

    void process_loop_functions();

    void visit_loop_function_calls(std::vector<call_info_struct> &calls);

    bool handle_special_loop_function(CallExpr *Call);

    /// field functions, see field_function.cpp
    bool is_field_function(const FunctionDecl *D);
    field_function_info *get_field_function(FunctionDecl *D);
    bool handle_field_function_call(CallExpr *Call);
    bool synthesize_offset_ref(CallExpr *Call, const ff_access &a, field_ref &r);
    void replace_field_function_args(srcBuf &loopBuf);
    std::string mapped_dir_name(srcBuf &loopBuf, const dir_ptr &d);

    bool handle_global_var_decl(Decl *D);

    // check if stmt is lf[par] = ... -type
    // bool is_field_parity_assignment(Stmt *s);

    bool handle_field_with_coordinate_stmt(Stmt *s);
    void field_with_coordinate_assign(Expr *lhs, Expr *rhs, SourceLocation oploc, char optype);
    void field_with_coordinate_read(Expr *E);
    bool handle_field_coordinate_expr(Expr *e);

    /// Does ; follow the statement?
    SourceRange getRangeWithSemicolon(Stmt *S, bool flag_error = true);
    SourceRange getRangeWithSemicolon(SourceRange sr, bool flag_error = true);
    bool hasSemicolonAfter(SourceRange sr);

    // void requireGloballyDefined(Expr *e);

    /// Entry point for the full site loop
    bool handle_full_loop_stmt(Stmt *ls, bool field_parity_ok);

    /// Function for each stmt within loop body
    bool handle_loop_body_stmt(Stmt *s);

    void remove_vars_out_of_scope(unsigned level);

    // add handle to get rewriter too - for source control
    Rewriter &getRewriter() {
        return TheRewriter;
    }

    /// Code generation headers start here
    /// Starting point for new code
    void generate_code(Stmt *S);

    void generate_parity_code(std::stringstream &code, const std::string &parity_name);
    void generate_selection_code(std::stringstream &code);

    void handle_field_info(std::stringstream &code, bool is_cow, Stmt *S);

    std::string get_filename_and_line(Stmt *S);
    std::string get_filename(Stmt *S);
    unsigned get_linenumber(Stmt *S);

    void handle_field_plus_offsets(std::stringstream &code, srcBuf &loopbuf, std::string &par,
                                   std::string &tail);

    std::set<const field_ref *> preload_loop_local_refs(
        const field_info &l, std::stringstream &code, srcBuf &loopBuf,
        const std::string &looping_var,
        const std::function<std::string(const std::string &, const std::string &)> &get,
        const std::function<std::string(const std::string &, const std::string &)> &nb_index,
        bool have_site);

    void generate_field_code(std::stringstream &code, bool &generate_wait_loops);

    void create_reduction_list(std::list<var_info> &vi_list,
                               std::list<loop_const_expr_ref> &ce_list);

    void handle_reduction_init(std::stringstream &code);
    void handle_loop_constants(std::stringstream &code, srcBuf &loopBuf);

    std::string backend_generate_code(Stmt *S, bool semicolon_at_end, srcBuf &loopBuf,
                                      bool generate_wait);
    void handle_reduction_result(std::stringstream &code);
    void mark_fields_changed(std::stringstream &code);

    bool check_loop_vectorizable(Stmt *S, int &vector_size, std::string &diag);

    /// Generate a header for starting communication and marking fields changed
    std::string generate_code_cpu(Stmt *S, bool semicolon_at_end, srcBuf &sb, bool generate_wait);
    std::string generate_code_gpu(Stmt *S, bool semicolon_at_end, srcBuf &sb, bool generate_wait);
    std::string local_using_declarations(Stmt *S);
    void collect_local_usings(Stmt *st, Stmt *loop, SourceLocation loop_loc, std::string &out);
    void generate_openacc_loop_header(std::stringstream &code);
    //   std::string generate_code_openacc(Stmt *S, bool semicolon_at_end, srcBuf &sb);
    std::string generate_code_avx(Stmt *S, bool semicolon_at_end, srcBuf &sb, bool generate_wait);

    /// Check if the field type is vectorizable and how
    vectorization_info inspect_field_type(Expr *fE);

    /// Find the "base" of compound expr, e.g. a in "a[i]"
    Expr *find_base_expr(Expr *E);

    /// Try to find the "root" of compound variable ref, i.e.
    /// the DeclRefExpr where Expr belongs.  Can also return CXXThisExpr
    Expr *find_root_variable(Expr *E);

    bool is_variable_loop_local(VarDecl *decl);

    /// Generate a candidate for a kernel name
    std::string make_kernel_name();

    /// Change field references within loops
    void replace_field_refs_and_funcs(srcBuf &sb);

    /// utility used in finding pragmas on the previous line
    bool is_preceded_by_pragma(SourceLocation l, std::string &args, SourceLocation &ploc);

    void set_writeBuf(const FileID fid);

    SourceRange get_func_decl_range(FunctionDecl *f);

    void ast_dump(const Stmt *s);
    void ast_dump(const Decl *d);
    void ast_dump(const FunctionDecl *d);
    void ast_dump_header(const char *s, const SourceRange sr, bool is_function);

    bool is_disallowed_decl_type(VarDecl *var);
};

/// An AST Visitor for checking constraints for a field
/// reference expression. Walks the tree to check each
/// variable reference
class FieldRefChecker : public GeneralVisitor, public RecursiveASTVisitor<FieldRefChecker> {
  private:
    bool found_loop_local_var = false;
    var_info *vip;

  public:
    using GeneralVisitor::GeneralVisitor;

    bool TraverseStmt(Stmt *s);
    bool VisitDeclRefExpr(DeclRefExpr *e);
    bool isLoopLocal() {
        return found_loop_local_var;
    }
    var_info *getLocalVarInfo() {
        if (found_loop_local_var)
            return vip;
        else
            return nullptr;
    }
};

/// An AST Visitor for checking constraints for assigments
/// in lattice loops
class LoopAssignChecker : public GeneralVisitor, public RecursiveASTVisitor<LoopAssignChecker> {
  public:
    using GeneralVisitor::GeneralVisitor;

    bool TraverseStmt(Stmt *s);
    bool VisitDeclRefExpr(DeclRefExpr *e);
};

#endif
