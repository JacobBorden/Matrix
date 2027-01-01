// One immutable legacy definition per executable; checks remain active under NDEBUG.
#include LEGACY_HEADER
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
int passed=0,failed=0;
void check(bool ok,const std::string& name){std::cout<<(ok?"PASS ":"FAIL ")<<name<<'\n';ok?++passed:++failed;}
template<class F> bool rejects(F f){try{f();}catch(const std::runtime_error&){return true;}return false;}
template<class T> Matrix::Matrix<T> input(){Matrix::Matrix<T> m(2,3);const int a[6]={-9,-4,0,3,8,13};for(size_t r=0;r<2;++r)for(size_t c=0;c<3;++c)m[r][c]=T(a[3*r+c]);return m;}
template<class T> bool values(const Matrix::Matrix<T>& m,T divisor){const int a[6]={-9,-4,0,3,8,13};for(size_t r=0;r<2;++r)for(size_t c=0;c<3;++c){T expected=T(a[3*r+c])/divisor;if(m[r][c]!=expected)return false;}return m.rows()==2&&m.cols()==3;}
template<class T> void basic(const std::string& tag){
    using M=Matrix::Matrix<T>;
    static_assert(std::is_same<decltype(std::declval<const M&>()/T(2)),M>::value,"division returns value");
    static_assert(std::is_same<decltype(std::declval<M&>()/=T(2)),M&>::value,"assignment returns reference");
    M source=input<T>();const M& constant=source;auto result=constant/T(2);
    check(values(result,T(2)),tag+" copy_values_shape");check(values(source,T(1)),tag+" source_unchanged");
    result[0][0]=T(99);check(source[0][0]==T(-9),tag+" copy_independent");
    M assigned=input<T>();M& alias=(assigned/=T(2));check(&alias==&assigned,tag+" assignment_alias");check(values(assigned,T(2)),tag+" assignment_values");
    check(values(constant/T(-2),T(-2)),tag+" negative_divisor");
    M empty;auto e=empty/T(2);check(e.rows()==0&&e.cols()==0,tag+" empty_copy");
    check(&(empty/=T(2))==&empty&&empty.rows()==0&&empty.cols()==0,tag+" empty_assignment");
    if constexpr(std::is_floating_point<T>::value){
        for(T divisor:{T(0),T(-0.0),T(1e-12),T(-1e-12)}){
            M a=input<T>();check(rejects([&]{auto x=a/divisor;(void)x;}),tag+" small_copy_rejected");check(values(a,T(1)),tag+" small_copy_preserved");
            check(rejects([&]{a/=divisor;}),tag+" small_assignment_rejected");check(values(a,T(1)),tag+" small_assignment_preserved");
        }
        const T threshold=T(1e-9);
        const T cases[3]={std::nextafter(threshold,T(0)),threshold,std::nextafter(threshold,std::numeric_limits<T>::infinity())};
        for(T d:cases){
#ifdef NEURO
            bool expected_reject=d<threshold;
#else
            // Bitmap compares promoted float to double 1e-9; rounded float threshold lies below it.
            bool expected_reject=static_cast<double>(d)<1e-9;
#endif
            M a=input<T>();bool copy_reject=false;bool ok=false;try{auto x=a/d;ok=values(x,d);}catch(const std::runtime_error&){copy_reject=true;}
            check(copy_reject==expected_reject&&(copy_reject||ok)&&values(a,T(1)),tag+" threshold_copy");
            bool assignment_reject=false;try{a/=d;}catch(const std::runtime_error&){assignment_reject=true;}
            check(assignment_reject==expected_reject&&values(a,expected_reject?T(1):d),tag+" threshold_assignment");
        }
    }
}

// Proposed adapter contract only. Keep the raw operators in the diagnostic probes.
using IntMatrix = Matrix::Matrix<int>;

void require_nonzero(int divisor) {
    if (divisor == 0) throw std::runtime_error("Division by zero.");
}

IntMatrix checked_divide(const IntMatrix& source, const int& divisor) {
    require_nonzero(divisor);
    return source / divisor;
}

IntMatrix& checked_divide_assign(IntMatrix& source, const int& divisor) {
    require_nonzero(divisor);
    return source /= divisor;
}

void integer_zero_contract(IntMatrix source, size_t rows, size_t cols) {
    const std::string tag = "checked int " + std::to_string(rows) + "x" + std::to_string(cols) + " ";
    const bool populated = rows && cols;
    auto matches = [&](const IntMatrix& m, int divisor) {
        if (m.rows() != rows || m.cols() != cols) return false;
        for (size_t i = 0; i < rows; ++i)
            if (m[i].size() != cols) return false;
        return !populated || values(m, divisor);
    };
    if ((populated && (rows != 2 || cols != 3)) || !matches(source, 1))
        throw std::logic_error(tag + "invalid fixture");
    const int* first = populated ? &source[0][0] : nullptr;
    const int* second = populated ? &source[1][0] : nullptr;
    auto preserved = [&] {
        return matches(source, 1) &&
               (!populated || (&source[0][0] == first && &source[1][0] == second));
    };

    check(rejects([&] { (void)checked_divide(source, 0); }), tag + "copy rejected");
    check(preserved(), tag + "copy rejection preserved input");
    auto quotient = checked_divide(source, -2);
    const bool correct = matches(quotient, -2);
    check(correct, tag + "copy retry");
    if (correct && populated) quotient[0][0] = 99;
    check(preserved(), tag + "copy independent");

    check(rejects([&] { checked_divide_assign(source, 0); }), tag + "assignment rejected");
    check(preserved(), tag + "assignment rejection preserved input");
    auto& alias = checked_divide_assign(source, -2);
    check(&alias == &source, tag + "assignment retry alias");
    check(matches(source, -2), tag + "assignment retry");
}

// Proposed Bitmap adapter over the pinned Neuro operators. Keep Neuro's
// element-type comparison intact for callers using the native interface.
template<class T>
T bitmap_divisor(T divisor) {
    if (std::abs(divisor) < 1e-9)
        throw std::runtime_error("Division by zero or near-zero scalar.");
    return divisor;
}

template<class T, class Prepare>
void floating_threshold_contract(const std::string& name, Prepare prepare, bool reject_at_limit) {
    using M = Matrix::Matrix<T>;
    const T limit = T(1e-9);
    struct Boundary { const char* label; T magnitude; bool reject; };
    const Boundary cases[] = {
        {"below", std::nextafter(limit, T(0)), true},
        {"at", limit, reject_at_limit},
        {"above", std::nextafter(limit, std::numeric_limits<T>::infinity()), false},
    };
    struct Shape { size_t rows, cols; };
    const Shape shapes[] = {{2, 3}, {0, 0}, {0, 3}, {2, 0}};
    for (const auto shape : shapes) {
        const size_t rows = shape.rows, cols = shape.cols;
        const bool populated = rows && cols;
        auto matches = [&](const M& m, T divisor) {
            if (m.rows() != rows || m.cols() != cols) return false;
            for (size_t r = 0; r < rows; ++r)
                if (m[r].size() != cols) return false;
            return !populated || (values(m, divisor) &&
                   std::signbit(m[0][2]) == std::signbit(divisor));
        };
        for (const auto& boundary : cases) {
            for (T sign : {T(1), T(-1)}) {
                const T d = sign * boundary.magnitude;
                const std::string tag = name + " " + std::to_string(rows) + "x" +
                    std::to_string(cols) + (sign < 0 ? " negative " : " positive ") + boundary.label;
                M source = populated ? input<T>() : M(rows, cols);
                const M& original = source;
                const T* first = populated ? &original[0][0] : nullptr;
                const T* second = populated ? &original[1][0] : nullptr;
                auto preserved = [&] {
                    return matches(original, T(1)) && (!populated ||
                           (&original[0][0] == first && &original[1][0] == second));
                };

                bool correct_copy = false;
                const bool copy_rejected = rejects([&] {
                    auto quotient = original / prepare(d);
                    correct_copy = matches(quotient, d);
                    if (correct_copy && populated) quotient[0][0] = T(99);
                });
                check(boundary.reject ? copy_rejected : !copy_rejected && correct_copy, tag + " copy");
                check(preserved(), tag + " source unchanged");

                M* result = nullptr;
                const bool assign_rejected = rejects([&] { result = &(source /= prepare(d)); });
                check(boundary.reject ? assign_rejected : !assign_rejected && result == &source,
                      tag + " assignment");
                check(boundary.reject ? preserved() : matches(source, d), tag + " assignment state");
            }
        }
    }
}

void floating_thresholds() {
    // The expected boundary table assumes the pinned binary32 rounding direction.
    static_assert(static_cast<double>(float(1e-9)) < 1e-9);
    auto native = [](auto d) { return d; };
#ifdef NEURO
    floating_threshold_contract<float>("Neuro float", native, false);
    floating_threshold_contract<double>("Neuro double", native, false);
    floating_threshold_contract<float>("Bitmap adapter float", bitmap_divisor<float>, true);
    floating_threshold_contract<double>("Bitmap adapter double", bitmap_divisor<double>, false);
#else
    floating_threshold_contract<float>("Bitmap float", native, true);
    floating_threshold_contract<double>("Bitmap double", native, false);
#endif
}

int main(int argc,char** argv){
    if(argc==2){ // Diagnostic-only child. UBSan terminates Neuro before undefined division completes.
        auto m=input<int>();volatile int runtime_zero=0;const int zero=runtime_zero;
        bool rejected=rejects([&]{if(std::string(argv[1])=="--integer-zero-assign")m/=zero;else{auto x=m/zero;(void)x;}});
        std::cout<<(rejected?"INTEGER_ZERO_REJECTED":"INTEGER_ZERO_NOT_REJECTED")<<'\n';return rejected?0:2;
    }
    basic<float>("float");basic<double>("double");basic<int>("int");
    floating_thresholds();
    integer_zero_contract(input<int>(), 2, 3);
    integer_zero_contract(IntMatrix(), 0, 0);
    integer_zero_contract(IntMatrix(0, 3), 0, 3);
    integer_zero_contract(IntMatrix(2, 0), 2, 0);
    Matrix::Matrix<int> empty;
#ifdef NEURO
    check(!rejects([&]{auto x=empty/0;check(x.rows()==0&&x.cols()==0,"int empty_zero_shape");}),"int empty_zero_copy_bypasses_guard");
    check(!rejects([&]{empty/=0;}),"int empty_zero_assignment_bypasses_guard");
#else
    check(rejects([&]{auto x=empty/0;(void)x;}),"int empty_zero_copy_rejected");
    check(rejects([&]{empty/=0;}),"int empty_zero_assignment_rejected");
    check(empty.rows()==0&&empty.cols()==0,"int empty_zero_shape");
#endif
    std::cout<<"RESULT passed="<<passed<<" failed="<<failed<<'\n';return failed?1:0;
}
