#ifndef HILAPP_H
#define HILAPP_H

#include <string>
#include <vector>
#include <list>
#include <set>
#include <map>
#include <optional>
#include <cstdlib>
#include <iostream>

#include "clang/AST/AST.h"
#include "clang/AST/ASTConsumer.h"
#include "clang/AST/RecursiveASTVisitor.h"
#include "clang/Frontend/ASTConsumers.h"
#include "clang/Frontend/FrontendActions.h"
#include "clang/Frontend/CompilerInstance.h"
#include "clang/Tooling/Tooling.h"
#include "clang/Rewrite/Core/Rewriter.h"

#include "srcbuf.h"
#include "llvm_hilapp_compat.h"

// set namespaces globally
using namespace clang;
// using namespace clang::driver;
using namespace clang::tooling;

// constant names for program
const std::string program_name("hilapp");
const std::string default_output_suffix("cpt");
const std::string out_only_keyword("out_only");
const std::string const_function_keyword("const_function");

const std::string name_prefix("HILA_");
const std::string var_name_prefix(name_prefix + "_var_");
const std::string field_name_prefix(name_prefix + "_field_");
const std::string type_name_prefix(name_prefix + "_type_");
const std::string kernel_name_prefix(name_prefix + "_kernel_");

const std::string looping_var(name_prefix + "_index");
const std::string parity_var_name(name_prefix + "_parity");

const std::string looping_cv(name_prefix + "_loop_cv");

enum class reduction { NONE, SUM, PRODUCT }; // TBD:  MIN MAX MINLOC MAXLOC
enum class Parity { none, even, odd, all };

/// The following section contains command line options and functions
/// for implementing a backend

// variables describing the type of code to be generated
struct codetype {
    bool cuda = false;
    bool hip = false;
    bool vectorize = false;
    int vector_size = 1;
    bool openacc = false;
    bool openmp = false;
    bool kernelize = false;
    bool GPU = false;
};

extern codetype target; // make this global var

namespace cmdline {
// command line options
extern llvm::cl::opt<bool> dump_ast;
extern llvm::cl::opt<bool> no_include;
extern llvm::cl::opt<bool> show_includes;
extern llvm::cl::opt<std::string> dummy_def;
extern llvm::cl::opt<std::string> dummy_incl;
extern llvm::cl::opt<bool> funcinfo;
extern llvm::cl::opt<bool> no_output;
extern llvm::cl::opt<bool> syntax_only;
extern llvm::cl::opt<bool> check_initialization;
extern llvm::cl::opt<bool> idx_eval_diags;
extern llvm::cl::opt<std::string> output_filename;
extern llvm::cl::opt<std::string> static_compiler;
extern llvm::cl::opt<bool> vanilla;
extern llvm::cl::opt<bool> CUDA;
extern llvm::cl::opt<bool> HIP;
extern llvm::cl::opt<bool> AVX512;
extern llvm::cl::opt<bool> AVX;
extern llvm::cl::opt<bool> SSE;
extern llvm::cl::opt<bool> openacc;
extern llvm::cl::opt<bool> c_openmp;
extern llvm::cl::opt<int> vectorize;
extern llvm::cl::opt<bool> no_interleaved_comm;
// extern llvm::cl::opt<bool> no_mpi;
extern llvm::cl::opt<int> verbosity;
extern llvm::cl::opt<int> avx_info;
extern llvm::cl::opt<bool> comment_pragmas;
extern llvm::cl::opt<bool> no_rng_link_check;
extern llvm::cl::opt<std::string> cppstd;

// save also the original argc and argv
extern int argc;
extern const char **argv;
}; // namespace cmdline

namespace state {
extern bool compile_errors_occurred; // = false;

/// Link-time check of '#pragma hila contains_rng' consistency between files.
/// rng_check_defs: symbols defined in this file, one for each externally visible function
///                 defined here which does not use random numbers.
/// rng_check_refs: symbols referenced in this file, one for each function called in a site
///                 loop without visible body and without contains_rng.
/// A function which uses random numbers does not define its symbol, so a reference to it
/// fails at link time.
extern std::set<std::string> rng_check_defs;
extern std::set<std::string> rng_check_refs;
};

extern llvm::cl::OptionCategory HilappCategory;

/**
 * @brief class storing global state variables used in parsing
 *
 */
struct global_state {
    std::string main_file_name = "";
    bool assert_loop_parity = false;
    std::string full_loop_text = "";
    bool in_func_template = false;
    // bool in_class_template = false;
    TemplateParameterList *function_tpl = nullptr;
    //  std::vector<const TemplateParameterList *> class_templ_params = {};
    //  std::vector<const TemplateArgumentList *> class_templ_args = {};
    FunctionDecl *currentFunctionDecl = nullptr;
    int namespace_level = 0;
    SourceRange namespace_range;

    /// Describes a code location
    struct location_struct {
        SourceLocation function;
        SourceLocation top;
        SourceLocation bot;
        SourceLocation loop;
        SourceLocation kernels;
    } location;
};

/// field_ref contains info about references to field vars within loops
struct field_ref {
    Expr *fullExpr;          // full expression a[X+d]
    Expr *nameExpr;          // name "a"
    Expr *parityExpr;        // expr within [], here "X+d" or "X+e_x+e_y"
    std::string direxpr_s;   // original dir expr: "d" or "e_x+e_y" etc.
    struct field_info *info; // ptr to field info struct
    int sequence;            // sequence of the full stmt where ref appears
    bool is_written, is_read;
    bool is_direction;          // true if ref contains nn OR offset Direction - used as a
                                // general flag
    bool is_constant_direction; // true if dir is const. e_x etc.
    bool is_offset;             // true if dir is for offset instead of simple Direction
    bool is_loop_local_dir;     // if dir depends on loop local var - not known outside loop
    unsigned constant_value;
    // axis offset X + k*dir read directly from deep halo (HALO_DEPTH > 1), k >= 2.
    // deep_k == 0 if not
    int deep_k;
    Expr *deep_dirExpr; // the Direction expression
    bool deep_negate;   // if true, the direction is -(deep_dirExpr)
    // the assignment expr if ref is the lhs of plain f[X] = ... whose value is not used,
    // nullptr otherwise.  Used for writing the field directly at the assignment
    Expr *assignExpr;
    // nn Direction expression d of X + d or X - d (dir_negate), nullptr if not nn
    Expr *dirE;
    bool dir_negate;
    // refs synthesized for accesses in field functions (field_function.cpp) have no
    // fullExpr and parityExpr: ff_call is the call, the code for the access is stored
    // in replacement
    Expr *ff_call;
    std::string replacement;
    std::string deep_dir_str; // deep halo direction if no deep_dirExpr (constant)

    // field accessed with index that depends on a loop local variable, eg U[mu] inside
    // foralldir(mu). Only the form base[index] is supported, ref_base is "U" and ref_index "mu".
    // ref_idx_set holds the values the index can have, obtained from
    // analyse_loop_local_field_refs()
    bool is_loop_local_ref;
    Expr *ref_base;
    Expr *ref_index;
    std::set<int64_t> ref_idx_set;

    // A nearest neighbour reference X + dir or X - dir (dirE, dir_negate above) with a loop local
    // direction: loop_local_dirs holds the (index value, direction) pairs the reference uses,
    // obtained in analyse_loop_local_field_refs(). The index value is that of ref_index for a field
    // with a loop local index, otherwise 0. If idx/dir are unknown all directions are gathered
    std::set<std::pair<int64_t, int64_t>> loop_local_dirs;
    bool loop_local_dirs_known;

    // Conditional gathers, see loop_param_info: for each (index value, direction) the reference
    // uses, the combinations of the loop parameter values with which it is used, as a bit mask.
    // The index value is as in loop_local_dirs, the direction is that of loop_local_dirs or -1 for
    // the direction of a reference without a loop local direction (e.g. f[X + e_x]).
    // param_use_any: the combinations with which any may be used. If !param_use_known, all are.
    std::map<std::pair<int64_t, int64_t>, uint64_t> param_use;
    uint64_t param_use_any;
    bool param_use_known;

    field_ref() {
        fullExpr = nameExpr = parityExpr = nullptr;
        direxpr_s.clear();
        info = nullptr;
        is_written = is_read = is_offset = is_direction = is_constant_direction =
            is_loop_local_dir = false;
        sequence = 0;
        deep_k = 0;
        deep_dirExpr = nullptr;
        deep_negate = false;
        assignExpr = nullptr;
        dirE = nullptr;
        dir_negate = false;
        ff_call = nullptr;
        is_loop_local_ref = false;
        ref_base = ref_index = nullptr;
        loop_local_dirs_known = false;
        param_use_any = 0;
        param_use_known = false;
    }

    ~field_ref() {
        direxpr_s.clear();
    }
};

/// dir_ptr is a "subfield" of field_info, storing Direction/offset of field ref
/// There may be several equivalent field[dir] -references within the loop,
/// these are described the same dir_ptr struct
struct dir_ptr {
    Expr *parityExpr; // pointer to full parity+dir expression (1st of equivalent ones)
    // Expr *dirExpr;            // non-null only for non-const. nn  NOT USEFUL
    std::string direxpr_s;             // Direction expression string (1st of equivalent ones)
    std::vector<field_ref *> ref_list; // pointers references equivalent to this Field[dir]
    unsigned count;             // how many genuine Direction refs?  if count==0 this is offset
    bool is_offset;             // is this dir offset?
    bool is_loop_local_dir;     // is direction expr loop local?
    bool is_constant_direction; // if constant nn
    unsigned constant_value;    // value of it
    std::string name_with_dir;  // new name for this Field[X+dir] -variable
    int deep_k;                 // > 0 for axis offset X + k*dir from deep halo, see field_ref
    Expr *deep_dirExpr;
    bool deep_negate;
    Expr *dirE;      // nn Direction expression, see field_ref
    bool dir_negate;
    std::string deep_dir_str; // see field_ref

    dir_ptr() {
        ref_list = {};
        parityExpr = nullptr;
        dirE = nullptr;
        dir_negate = false;
        count = 0;
        deep_k = 0;
        deep_dirExpr = nullptr;
        deep_negate = false;
        is_offset = is_constant_direction = is_loop_local_dir = false;
        name_with_dir.clear();
        direxpr_s.clear();
    }

    ~dir_ptr() {
        ref_list.clear();
        name_with_dir.clear();
        direxpr_s.clear();
    }
};

/// field_type_info contains information of the template argument of
/// Field<type> -expression.  Type is vectorizable if:
/// a) just float, double, int  or
/// b) is templated type, with float/double in template and  implements
///    the method using base_type = hila::arithmetic_type<T>;
enum class number_type { INT, UNSIGNED, LONG, UNSIGNED_LONG, FLOAT, DOUBLE, LONG_DOUBLE, UNKNOWN };

// Collection of legal number types
struct legal_types {
    std::vector<std::string> vector = {"int",     "unsigned", "long",
                                       "int64_t", "uint64_t", "unsigned long",
                                       "float",   "double",   "long double"};

    bool check_if_legal(std::string is_legal_type) {
        for (const auto &vector_element : this->vector) {
            if (is_legal_type == vector_element)
                return true;
        }
        return false;
    }

    std::string as_string() {
        const std::string delimiter = ", ";
        std::string vector_as_str;
        for (const auto &vector_element : this->vector)
            vector_as_str += vector_element + delimiter;
        return vector_as_str.erase(vector_as_str.size() - delimiter.size(), delimiter.size());
    }

    void add_type(std::string type) {
        auto temporary(this->vector);
        for (auto &element : temporary) {
            this->vector.push_back(type + "<" + element + ">");
        }
    }
};

/// Stores information about how a field is vectorized
struct vectorization_info {
    bool is_vectorizable;
    int vector_size;
    number_type basetype;
    std::string basetype_str;    // name of the base var
    std::string vectortype;      // basetype -> vectorized, e.g. "Vec4d" etc.
    std::string vectorized_type; // var.type now as vectorized
};

/// main struct for storing info about each field variable inside loops
/// one field_info for each loop variable
struct field_info {
    std::string type_template;         // This will be the <T> part of Field<T>
    std::string element_type;          // type of the element of Field
    std::string old_name;              // "name" of Field variable, can be an expression
    std::string new_name;              // replacement Field name
    std::string loop_ref_name;         // var which refers to payload, loop_ref_name v =
                                       // new_name->fs.payload
    std::vector<dir_ptr> dir_list;     // nb directions TODO: more general gather ptr
    std::vector<field_ref *> ref_list; // where the var is referred at
    Expr *nameExpr;                    // first of the name exprs to this Field
    vectorization_info vecinfo;        // info of the type in Field<type>

    bool is_written;        // is the Field written to in this loop
    bool is_read_atX;       // local read, i.e. Field[X]
    bool is_read_nb;        // read using nn-neighbours
    bool is_read_offset;    // read with an offset (non-nn) index
    bool is_loop_local_dir; // is read with loop local direction?
    bool is_read_atX_in_func; // read at X in a field function, see field_function.cpp
    int first_assign_seq;   // the sequence of the first assignment

    // A field accessed with a loop local index, e.g. U[mu] inside foralldir(mu)
    // fields in arrays (like GaugeField) can not be referred to outside the loop with old_name.
    // Instead there is one Field variable for each possible index value, generate names with
    // outside_loop_names()
    bool is_loop_local_ref;
    std::string ref_base_str;      // eg. "U" in U[mu]
    std::string ref_index_type;    // type of the index, eg "Direction"
    std::set<int64_t> ref_idx_set; // all possible values the index takes

    // The directions to gather for the loop local directions of the references, for each index
    // value (0 for a field without a loop local index). If loop_local_dirs_known is false, all
    // directions are gathered. See TopLevelVisitor::gather_directions().
    bool loop_local_dirs_known;
    std::map<int64_t, std::set<int64_t>> loop_local_gather_dirs;

    field_info() {
        type_template = old_name = new_name = loop_ref_name = "";
        is_written = is_read_nb = is_read_atX = is_read_offset = is_loop_local_dir = false;
        is_read_atX_in_func = false;
        is_loop_local_ref = false;
        loop_local_dirs_known = true;
        first_assign_seq = 0;
        dir_list = {};
        ref_list = {};
    }

    /// The expression of the field for the index value `idx`, e.g. "U[static_cast<Direction>(0)]"
    std::string loop_local_ref_expr(int64_t idx) const {
        return ref_base_str + "[static_cast<" + ref_index_type + ">(" + std::to_string(idx) + ")]";
    }

    /// The Field variables to use before and after the loop, e.g. for gathers: new_name, or for a
    /// field with a loop local index, need a variable for each possible index value..
    std::vector<std::string> outside_loop_names() const {
        if (!is_loop_local_ref)
            return {new_name};
        std::vector<std::string> names;
        for (int64_t idx : ref_idx_set)
            names.push_back(new_name + "_" + (idx < 0 ? "m" : "") + std::to_string(std::abs(idx)));
        return names;
    }

    ~field_info() {
        dir_list.clear();
        ref_list.clear();
        type_template.clear();
        old_name.clear();
        new_name.clear();
        loop_ref_name.clear();
    }
};

////////////////////////////////////////////////////////////////////////////////////////
/// Stores information about a single reference
/// to a variable
struct var_ref {
    DeclRefExpr *ref;
    // unsigned ind;
    std::string assignop;
    bool is_assigned;
};

/// This struct keeps track of all variables appearing in loops
/// variable can be external or defined inside loop (loop_local)
/// is_site_dependent means that the variable value can be site dependent,
/// which has implications for vectorization
struct var_info {
    std::vector<var_ref> refs;  // references of this var in loop
    std::string type;           // type as string
    std::string name;           // variable name
    std::string new_name;       // name to be used in loop
    VarDecl *decl;              // declaration of this var
    std::string reduction_name; // name of reduction variable
    std::vector<var_info *>
        dependent_vars;             // vector of var_infos which may affect is_site_dependent
    reduction reduction_type;       // what type of reduction
    vectorization_info vecinfo;     // info about vectorization
    bool is_loop_local;             // true if defined inside loop
    bool is_assigned;               // is the var assigned to
    bool is_site_dependent;         // is the value of variable site dependent
    bool is_special_reduction_type; // is variable defined with Reduction<T>
    bool is_raw;                    // is it raw access var?
    bool is_lambda_var_ref;         // is it a var ref to a lambda function

    var_info() {
        is_loop_local = is_assigned = is_site_dependent = is_special_reduction_type = is_raw =
            is_lambda_var_ref = false;
        decl = nullptr;
        reduction_type = reduction::NONE;
    }
};

///////////////////////////////////////////////////////////////////////////////////////////
/// Store reference to constant expression (field of a struct, array element)

struct loop_const_expr_ref {
    std::vector<Expr *> refs; // references of this expression in loop
    std::string type;         // type as string
    std::string expression;   // (1st) expression as string verbatim
    std::string exprstring;   // compressed expression as a string, for comparison
    std::string new_name;     // name to be used in loop
    reduction reduction_type; // is the expr used in reduction?  allow it
};


///////////////////////////////////////////////////////////////////////////////////////////
//  Store "array-type" references inside site loops
struct bracket_ref_t {
    Expr *E;                 // full bracket expression "a[i]"
    Expr *BASE;              // "a"  - can be DeclRefExpr, MemberExpr or CXXThisExpr
    Expr *DRE;               // Variable where this is found.  == BASE in simple cases
    std::vector<Expr *> Idx; // "i", one element per index - note outermost as first element
    Stmt *assign_stmt;       // if it is reduction ref, full assign stmt here
};

/// Stores information for a single reference to an loop-extern array or related
/// variable These are similar to variable references, but often need to be handled
/// differently
struct array_ref {
    std::vector<bracket_ref_t> refs; // vector of array references
    VarDecl *vd;                     // declaration of referred to variable
    std::string name;
    std::string new_name;
    std::string element_type;       // type of element
    std::string wrapper_type;       // if need to wrap this var
    size_t size;                    // size of array (if known)
    std::vector<size_t> dimensions; // multidimensional array size
    std::string size_expr;          // if only size expression known
    std::string data_ptr;           // == name for array, name.data() for others
    using reftype = enum { REPLACE, ARRAY, STD_VECTOR, STD_ARRAY, REDUCTION };
    reduction reduction_type;
    reftype type;

    array_ref() {
        refs = {};
        size = 0;
        dimensions.clear();
    }
};

/// store necessary information for vector reductions
// struct vector_reduction_ref {
//     CXXOperatorCallExpr *ref;
//     std::string type;
//     std::string index_name;
//     std::string vector_name;
//     std::string new_vector_name;
//     reduction reduction_type;
//     std::string reduction_name;
// };

/// store information about variable declarations
struct var_decl {
    VarDecl *decl;
    std::string name;
    std::string type;
    int scope;
};

/// store information about calls to special Hila functions
struct special_function_call {
    Expr *fullExpr;
    std::string full_expr;
    std::string name;
    std::string replace_expression;
    SourceRange replace_range;
    int scope;
};

/// Variables defined outside the site loop, whose values decide which gathers are needed, e.g. d1
/// in
///     foralldir(d1) onsites(ALL) foralldir(d2) if (d2 != d1) s[X] += f[d2][X + d1];
/// where f[d1] is not gathered in direction d1. These are Direction (values 0 ... NDIM-1), bool or
/// enum (values 0 ... n-1) variables. The loop body is evaluated for each combination of their
/// values, see TopLevelVisitor::analyse_loop_local_field_refs(). The combination is numbered
/// c = v_0 + size_0 * (v_1 + size_1 * (...)). Before the loop the variable HILA_param_bit_ is
/// 1 << c, or 1 << 63 if a value is not one of these, and a gather is done
/// if (HILA_param_bit_ & mask), where the mask has the bits of the combinations that use it and
/// bit 63. See TopLevelVisitor::gather_directions().
struct loop_param_info {
    std::vector<std::string> names;
    std::vector<int64_t> sizes;
    uint64_t n_combos = 0;      // product of the sizes, 0 if there are no parameters
    uint64_t failed_combos = 0; // the combinations for which the evaluation did not succeed

    static constexpr uint64_t max_combos = 63; // bit 63 is for other values
    static constexpr uint64_t other_values_bit = uint64_t(1) << 63;

    uint64_t all_combos() const {
        return n_combos == 0 ? 0 : (uint64_t(1) << n_combos) - 1;
    }
    void clear() {
        names.clear();
        sizes.clear();
        n_combos = failed_combos = 0;
    }
};

/// Stores the parity of the current loop: Expr, value (if known), Expr as string
struct loop_info_struct {
    const Expr *parity_expr;
    std::string parity_text; // parity text in source
    std::string parity_str;  // what string to use
    Parity parity_value;

    bool has_pragma_novector;
    bool has_pragma_access;
    bool has_pragma_safe;
    bool has_pragma_omp_parallel_region;
    const char *pragma_access_args;
    const char *pragma_safe_args;
    bool has_site_dependent_cond_or_index;    // if, for, while w. site dep. cond?
    bool contains_random;                     // does it contain rng (also in loop functions)?
    bool has_conditional;                     // if, for, while, switch, ternary in loop
    std::vector<var_info *> conditional_vars; // may depend on variables
    Expr *condExpr;
    bool need_loop_coordinate; // this is used for typewriter order
    loop_param_info params;    // see loop_param_info

    SourceRange range;

    inline void clear_except_external() { // do not remove parity values, may be set in loop init
        has_site_dependent_cond_or_index = contains_random = has_conditional =
            need_loop_coordinate = false;
        conditional_vars.clear();
        condExpr = nullptr;
        params.clear();
    }
};

/// Field functions: functions with an X_index_type parameter, which access the fields given
/// as parameters with f[X] or f[X + dir].  These can be called from site loops, see
/// field_function.cpp
enum class ff_param { OTHER, FIELD, X };

/// A field access f[X] or f[X + dir] in a field function, where dir is a constant or a
/// parameter of the function.  In the "value" form of the function each access is a
/// parameter, and the call site passes the field value
struct ff_access {
    int param;              // index of the Field parameter
    bool atX;               // f[X]
    bool is_const;          // constant direction
    unsigned const_value;   // its value, negative directions + 50 as in field_ref
    std::string const_str;  // and the direction as an expression valid anywhere
    int dir_param;          // index of the Direction parameter if not constant
    bool negate;            // f[X - dir]
    // f[X + offset], non-nn.  offset_tmpl is the offset expression where the parameters
    // are ff_param_marker(i), replaced with the arguments at the call.  Axis offset
    // X + axis_k * dir (|axis_k| >= 2, dir as above) can be read from the deep halo
    bool is_offset;
    std::string offset_tmpl;
    int axis_k;
};

/// marker for parameter i in ff_access::offset_tmpl
inline std::string ff_param_marker(int i) {
    return "HILA__ffparam" + std::to_string(i) + "_";
}

struct field_function_info {
    FunctionDecl *decl;               // the definition of the function (or template pattern)
    std::vector<ff_param> param_kind; // kind of each parameter
    std::vector<bool> read_atX;       // field parameter read at X
    std::vector<bool> read_nb;        // field parameter read at X + dir
    bool contains_random;
    bool ok;                              // false if there were errors
    std::vector<FunctionDecl *> instances; // GPU: instances whose callees are marked
    // value form: field values are passed as parameters, accesses lists these.
    // Otherwise the function accesses the fields (directions not known at the call)
    bool value_form;
    std::vector<ff_access> accesses;
};

/// a call to a field function inside a site loop
struct field_function_call {
    CallExpr *call;
    field_function_info *ffi;
    std::vector<field_ref *> refs; // value form: the refs for ffi->accesses
};

/// set the code for a field reference: replace the expression in the loop, or store it
/// for synthesized field function refs
inline void replace_field_ref(srcBuf &sb, field_ref *ref, const std::string &s) {
    if (ref->fullExpr != nullptr)
        sb.replace(ref->fullExpr, s);
    else
        ref->replacement = s;
}

/// Stores information about loop function arguments
struct argument_info {
    Expr *E;
    ParmVarDecl *PV;
    std::vector<var_info *> dependent_vars;
    bool is_modifiable;
    bool is_site_dependent;
    bool is_const;
    bool is_out_only;
    bool is_const_function;

    argument_info() {
        is_modifiable = is_site_dependent = is_out_only = is_const = is_const_function = false;
        E = nullptr;
        PV = nullptr;
        dependent_vars = {};
    }
};

/// Stores information about loop function calls
struct call_info_struct {
    FunctionDecl *funcdecl;
    CXXConstructorDecl *ctordecl;
    CallExpr *call;
    CXXConstructExpr *constructor;
    std::vector<argument_info> arguments;
    Expr *condExpr;
    number_type vector_type_only; // This is number_type::UNKNOWN if the type is not restricted
    argument_info object;
    bool decl_only;
    bool is_operator;
    bool is_method;
    bool is_vectorizable;
    bool is_site_dependent;
    bool has_site_dependent_conditional;
    bool contains_random;
    bool is_defaulted;         // We assume that Clang "default" classification functions
                               // do not need to be handled (incl. default methods)
    bool is_loop_local_lambda; // if it calls to a lambda function declared inside the loop

    call_info_struct() {
        call = nullptr;
        constructor = nullptr;
        funcdecl = nullptr;
        ctordecl = nullptr;
        arguments.clear();
        is_method = is_operator = is_site_dependent = contains_random = false;
        has_site_dependent_conditional = is_defaulted = is_loop_local_lambda = false;
        decl_only = false;
        is_vectorizable = true;
        vector_type_only = number_type::UNKNOWN;
    }
};

/// store information about SiteSelect and SiteValueSelect operations
struct selection_info {
    CXXMemberCallExpr *MCE; // select-expr in loop (a.select())
    Expr *ref;              // var expression 'a'
    Expr *assign_expr;      // assignment if value select
    std::string val_type;
    std::string new_name; //
    selection_info
        *previous_selection; // pointer to first ref to the same variable (otherwise nullptr)
    std::string valname;     // names of tmp variables - used for GPU code
    std::string maskname;
    std::string sitename;
};


/// accumulate reductions (except vector reductions).  This is done just before
/// code generation in codegen
struct reduction_expr {
    std::vector<Expr *> refs;   // refrences to this variable / expression
    std::string name;           // variable name or expression to be assigned
    std::string reduction_name; // name generated for use in loop to collect reduction
    std::string loop_name;      // name used in loop for avx or gpu targets
    std::string type;           // type as string
    var_info *variable; // if this reduction is a variable in var_info_list, point to it, otherwise
                        // nullptr
    reduction reduction_type;   // NONE or SUM
    bool is_special_reduction;  // true if special reduction var
    vectorization_info vecinfo; // is type avx vectorizable?
};


enum class pragma_hila {
    SKIP,
    AST_DUMP,
    LOOP_FUNCTION,
    NOVECTOR,
    NOT_VECTORIZABLE,
    CONTAINS_RNG,
    ACCESS,
    SAFE,
    IN_OMP_PARALLEL_REGION,
    CONSTANT_MEMORY
};

/// Pragma handling things
bool has_pragma_hila(const SourceManager &SM, SourceLocation l0, pragma_hila pragma,
                     SourceLocation &pragmaloc, const char **arg = nullptr);

/// Some sourceloc utilities

SourceLocation getNextLoc(const SourceManager &SM, SourceLocation sl, bool forward = true);
char getChar(const SourceManager &SM, SourceLocation sl);
SourceLocation findChar(const SourceManager &SM, SourceLocation sloc, char ct);
SourceLocation skipParens(const SourceManager &SM, SourceLocation sl, const char partype = '(');
SourceLocation skipString(const SourceManager &SM, SourceLocation sl);
std::string getNextWord(const SourceManager &SM, SourceLocation sl, SourceLocation *end = nullptr);
std::string getRangeText(const SourceManager &SM, SourceLocation begin, SourceLocation end);

bool write_output_file(const std::string &name, const std::string &buf);
reduction get_reduction_type(bool, const std::string &, var_info &);
void set_fid_modified(const FileID FID);
bool search_fid(const FileID FID);
srcBuf *get_file_buffer(Rewriter &R, const FileID fid);

/// reset the status of vectorizable types
void reset_vectorizable_types();

/// and clear loop function info
void clear_loop_functions_in_compilation_unit();

/// and field function info
void clear_field_functions_in_compilation_unit();

/// check if macro "name" is defined (non-function macros only)
bool is_macro_defined(const char *name, std::string *arg = nullptr);

/// Utility to check if typename is native number
number_type get_number_type(const std::string &s);

/// take global CI just in case
extern CompilerInstance *myCompilerInstance;
extern global_state global;
extern loop_info_struct loop_info;
extern codetype target;

/// global variable declarations - definitions on hilapp.cpp

extern ClassTemplateDecl *field_decl; // Ptr to field primary def in AST
extern const std::string field_storage_type;
extern const std::string field_type;

/// global lists used in modifying the site loops
/// but they contain pointers to list elements.  pointers to vector elems are not good!
extern std::list<field_ref> field_ref_list;
extern std::list<field_info> field_info_list;
extern std::list<array_ref> array_ref_list;
extern std::list<loop_const_expr_ref> loop_const_expr_ref_list;
extern std::list<special_function_call> special_function_call_list;
extern std::list<selection_info> selection_info_list;
extern std::vector<reduction_expr> reduction_list;
extern std::vector<field_function_call> field_function_call_list;


// struct func_prototype_struct {
//     FunctionDecl *decl;   // this is prototype decl
//     FunctionDecl *def;    // this should be the definition
//     int flag;             // use this for convenient information
// };

// extern std::vector<func_prototype_struct> prototype_vector;


#endif
