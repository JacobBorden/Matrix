// Exactly one immutable legacy definition per executable.
#include LEGACY_HEADER
#include <array>
#include <cmath>
#include <stdexcept>
#include <iostream>
#include <limits>
#include <string>
#include <type_traits>
int passed=0,failed=0;
void check(bool ok,const std::string& name){std::cout<<(ok?"PASS ":"FAIL ")<<name<<'\n';ok?++passed:++failed;}
template<class E,class F> bool rejects(F f){try{f();}catch(const E&){return true;}return false;}
template<class T> bool close(T a,T b){
    if constexpr(std::is_floating_point<T>::value)
        return std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=T(64)*std::numeric_limits<T>::epsilon()*std::max(T(1),std::abs(b));
    else return a==b;
}
template<class T> bool values(const Matrix::Matrix<T>& m,const T* expected,size_t rows,size_t cols){
    if(m.rows()!=rows||m.cols()!=cols)return false;
    for(size_t r=0;r<rows;++r)for(size_t c=0;c<cols;++c)if(!close(m[r][c],expected[r*cols+c]))return false;
    return true;
}
template<class T> void fixtures(const std::string& type){
    using M=Matrix::Matrix<T>;
    M empty;auto ei=empty.Inverse();check(ei.rows()==0&&ei.cols()==0,type+" empty");
    M scalar(1,1);scalar[0][0]=T(-4);const T scalar_expected[1]={T(1)/T(-4)};
    check(values(scalar.Inverse(),scalar_expected,1,1),type+" scalar");
    M a(2,2);const T original[4]={4,7,2,6};
    for(size_t r=0;r<2;++r)for(size_t c=0;c<2;++c)a[r][c]=original[2*r+c];
    const M& ca=a;auto inverse=ca.Inverse();
    // Analytic adjugate / 10; legacy integer reciprocal truncates to zero.
    const T expected[4]={T(6)*(T(1)/T(10)),T(-7)*(T(1)/T(10)),T(-2)*(T(1)/T(10)),T(4)*(T(1)/T(10))};
    check(values(inverse,expected,2,2),type+" two_by_two_analytic");
    check(values(a,original,2,2),type+" const_input_unchanged");
    inverse[0][0]=T(99);check(values(a,original,2,2),type+" independent_result");
    M three(3,3);const T v[9]={1,2,3,0,1,4,5,6,0};const T inv3[9]={-24,18,5,20,-15,-4,-5,4,1};
    for(size_t r=0;r<3;++r)for(size_t c=0;c<3;++c)three[r][c]=v[3*r+c];
    check(values(three.Inverse(),inv3,3,3),type+" three_by_three_unimodular");
    M swap(2,2);swap[0][1]=1;swap[1][0]=1;const T permutation[4]={0,1,1,0};
    check(values(swap.Inverse(),permutation,2,2),type+" negative_determinant");
    M wide(2,3),tall(3,2);wide[0][0]=T(9);
    check(rejects<std::invalid_argument>([&]{wide.Inverse();}),type+" wide_rejected");
    check(rejects<std::invalid_argument>([&]{tall.Inverse();}),type+" tall_rejected");
    check(wide.rows()==2&&wide.cols()==3&&wide[0][0]==T(9),type+" nonsquare_input_preserved");
    if constexpr(std::is_floating_point<T>::value){
        M singular(2,2);singular[0][0]=1;singular[0][1]=2;singular[1][0]=2;singular[1][1]=4;
        check(rejects<std::runtime_error>([&]{singular.Inverse();}),type+" singular_rejected");
        const T s[4]={1,2,2,4};check(values(singular,s,2,2),type+" singular_preserved");
        M tiny(1,1);tiny[0][0]=T(1e-12);check(rejects<std::runtime_error>([&]{tiny.Inverse();}),type+" small_nonsingular_rejected");
        const T threshold=T(1e-9);
        tiny[0][0]=std::nextafter(threshold,T(0));check(rejects<std::runtime_error>([&]{tiny.Inverse();}),type+" below_threshold_rejected");
        tiny[0][0]=threshold;
#ifdef NEURO
        const bool exact_reject=false;
#else
        const bool exact_reject=double(threshold)<1e-9;
#endif
        bool rejected=false,correct=true;try{auto result=tiny.Inverse();correct=close(result[0][0],T(1)/threshold);}catch(const std::runtime_error&){rejected=true;}
        check(rejected==exact_reject&&correct,type+" exact_threshold_contract");
        tiny[0][0]=std::nextafter(threshold,std::numeric_limits<T>::infinity());
        auto above=tiny.Inverse();check(close(above[0][0],T(1)/tiny[0][0]),type+" above_threshold_accepted");
        tiny[0][0]=-threshold;check(rejects<std::runtime_error>([&]{tiny.Inverse();})==exact_reject,type+" negative_threshold_contract");
    }
}
using IntMatrix = Matrix::Matrix<int>;

// Fixture only. Bitmap is the native reference. Leave shape checks and
// the empty result to Inverse(), and never invoke Neuro on a zero determinant.
IntMatrix checked_inverse(const IntMatrix& input) {
#ifdef NEURO
    if (input.rows() != 0 && input.rows() == input.cols() && input.Determinant() == 0)
        throw std::runtime_error("Singular integer matrix");
#endif
    return input.Inverse();
}

template<size_t N>
void singular_retry(std::array<int, N*N> original, int repaired_corner,
                    const std::array<int, N*N>& expected) {
    const std::string tag = "int inverse " + std::to_string(N) + "x" + std::to_string(N) + " ";
    IntMatrix input(N, N);
    std::array<const int*, N> rows{};
    for (size_t r = 0; r < N; ++r) {
        for (size_t c = 0; c < N; ++c) input[r][c] = original[r*N+c];
        rows[r] = &input[r][0];
    }
    auto preserved = [&] {
        if (input.rows() != N || input.cols() != N) return false;
        for (size_t r = 0; r < N; ++r)
            if (input[r].size() != N || &input[r][0] != rows[r]) return false;
        return values(input, original.data(), N, N);
    };

    check(rejects<std::runtime_error>([&] { (void)checked_inverse(input); }), tag + "rejected");
    const bool intact = preserved();
    check(intact, tag + "rejection preserved values and storage");
    if (!intact) return;

    // A single edit makes the determinant +1 or -1, so the inverse is exact.
    original.back() = repaired_corner;
    input[N-1][N-1] = repaired_corner;
    auto result = checked_inverse(input);
    const bool correct = values(result, expected.data(), N, N);
    check(correct, tag + "retry");
    if (correct) result[0][0] = 99;
    check(correct && preserved(), tag + "independent retry result");
}

void integer_inverse_contract() {
    singular_retry<1>({0}, 1, {1});
    singular_retry<2>({1,2, 2,4}, 3, {-3,2, 2,-1});
    singular_retry<3>({1,0,1, 0,1,1, 1,1,2}, 3, {2,1,-1, 1,2,-1, -1,-1,1});

    const auto empty = checked_inverse(IntMatrix{});
    check(empty.rows() == 0 && empty.cols() == 0, "int inverse empty");
    check(rejects<std::invalid_argument>([] { (void)checked_inverse(IntMatrix(2,3)); }),
          "int inverse wide");
    check(rejects<std::invalid_argument>([] { (void)checked_inverse(IntMatrix(3,2)); }),
          "int inverse tall");
    IntMatrix diagonal(2,2);
    diagonal[0][0] = 1;
    diagonal[1][1] = 2;
    const int zeros[] = {0,0,0,0};
    check(values(checked_inverse(diagonal), zeros, 2, 2), "int inverse truncated reciprocal");
}

#ifdef NEURO
// Test-only comparison over the pinned Neuro inverse. At size four this
// alone cannot reproduce Bitmap's pivoted determinant (see below).
template<class T>
Matrix::Matrix<T> bitmap_threshold_only(const Matrix::Matrix<T>& input) {
    static_assert(std::is_floating_point_v<T>);
    if (input.rows() && input.rows() == input.cols() &&
        std::abs(input.Determinant()) < 1e-9)
        throw std::runtime_error("Matrix is singular (or nearly singular) and cannot be inverted.");
    return input.Inverse();
}
#endif

template<size_t N, class T, class Invert>
void inverse_boundary(const std::string& tag, Invert invert, bool reject, T det,
                      const std::array<T, N*N>& original,
                      const std::array<T, N*N>& adjugate) {
    Matrix::Matrix<T> input(N, N);
    std::array<const T*, N> rows{};
    for (size_t r = 0; r < N; ++r) {
        for (size_t c = 0; c < N; ++c) input[r][c] = original[r*N+c];
        rows[r] = &input[r][0];
    }

    bool correct = false;
    const bool rejected = rejects<std::runtime_error>([&] {
        auto result = invert(input);
        if (reject || result.rows() != N || result.cols() != N) return;
        const T reciprocal = T(1) / det;
        for (size_t r = 0; r < N; ++r) {
            if (result[r].size() != N) return;
            for (size_t c = 0; c < N; ++c)
                if (result[r][c] != adjugate[r*N+c] * reciprocal) return;
        }
        result[0][0] = T(99);
        correct = true;
    });
    const auto label = tag + " " + std::to_string(N) + "x" + std::to_string(N);
    check(reject ? rejected : !rejected && correct, label + " inverse");

    // The general absolute tolerance would mask a change from det/2 to zero.
    bool intact = input.rows() == N && input.cols() == N;
    for (size_t r = 0; intact && r < N; ++r) {
        intact = input[r].size() == N && &input[r][0] == rows[r];
        for (size_t c = 0; intact && c < N; ++c)
            intact = input[r][c] == original[r*N+c];
    }
    check(intact, label + " input values and storage");
}

template<class T, class Invert>
void floating_inverse_contract(const std::string& name, Invert invert, bool reject_at_limit) {
    using M = Matrix::Matrix<T>;
    const auto empty = invert(M{});
    check(empty.rows() == 0 && empty.cols() == 0, name + " empty");
    check(rejects<std::invalid_argument>([&] { (void)invert(M(2,3)); }), name + " wide");
    check(rejects<std::invalid_argument>([&] { (void)invert(M(3,2)); }), name + " tall");

    const T limit = T(1e-9);
    struct Boundary { const char* label; T magnitude; bool reject; };
    const Boundary cases[] = {
        {"below", std::nextafter(limit, T(0)), true},
        {"at", limit, reject_at_limit},
        {"above", std::nextafter(limit, std::numeric_limits<T>::infinity()), false},
    };
    for (const auto& boundary : cases) {
        for (T sign : {T(1), T(-1)}) {
            const T d = sign * boundary.magnitude;
            const T half = d / T(2);
            const auto tag = name + (sign < 0 ? " negative " : " positive ") + boundary.label;
            // Powers of two give determinant d exactly even when no entry is d.
            inverse_boundary<1>(tag, invert, boundary.reject, d, {d}, {1});
            inverse_boundary<2>(tag, invert, boundary.reject, d,
                                {0,2, -half,3}, {3,-2, half,0});
            inverse_boundary<3>(tag, invert, boundary.reject, d,
                                {1,1,0, 0,0,2, 0,-half,3},
                                {d,-3,2, 0,3,-2, 0,half,0});
        }
    }
}

void floating_inverse_thresholds() {
    static_assert(static_cast<double>(float(1e-9)) < 1e-9);
    auto native = [](const auto& input) { return input.Inverse(); };
#ifdef NEURO
    floating_inverse_contract<float>("Neuro float", native, false);
    floating_inverse_contract<double>("Neuro double", native, false);
    floating_inverse_contract<float>("Bitmap adapter float", bitmap_threshold_only<float>, true);
    floating_inverse_contract<double>("Bitmap adapter double", bitmap_threshold_only<double>, false);
#else
    floating_inverse_contract<float>("Bitmap float", native, true);
    floating_inverse_contract<double>("Bitmap double", native, false);
#endif
}

// Swap the last two rows of diag(x,a,b,1). Neuro rounds -x*(a*b),
// Bitmap swaps them back and rounds ((-x)*a)*b. The 3x3 minors still
// use cofactors on both pins, even when the full determinant differs.
template<class T>
void pivot_boundary(const std::string& name, T magnitude, int a, int b,
                    T cofactor, T pivoted) {
    using M = Matrix::Matrix<T>;
    for (T sign : {T(1), T(-1)}) {
        const T x = -sign * magnitude;
        const std::array<T,16> input = {x,0,0,0, 0,T(a),0,0, 0,0,0,1, 0,0,T(b),0};
        const std::array<T,16> adjugate = {
            -T(a*b),0,0,0, 0,-x*b,0,0, 0,0,0,-x*a, 0,0,sign*cofactor,0
        };
        const auto tag = name + (sign < 0 ? " negative" : " positive");
        const bool bitmap_reject = pivoted < 1e-9;
#ifdef NEURO
        const T det = sign * cofactor;
        const bool reject = cofactor < T(1e-9);
        // Negative control. The comparison-only adapter gives the opposite
        // decision from native Bitmap on every one of these inputs.
        inverse_boundary<4>(tag + " comparison only", bitmap_threshold_only<T>,
                            !bitmap_reject, det, input, adjugate);
#else
        const T det = sign * pivoted;
        const bool reject = bitmap_reject;
#endif
        auto native = [&](const M& matrix) {
            check(matrix.Determinant() == det, tag + " 4x4 determinant");
            return matrix.Inverse();
        };
        inverse_boundary<4>(tag, native, reject, det, input, adjugate);
    }
}

void pivoted_inverse_thresholds() {
    // Fixed binary inputs and independently rounded determinant magnitudes.
    // Each pair straddles Bitmap's strict comparison against double 1e-9.
    static_assert(std::numeric_limits<float>::is_iec559 && std::numeric_limits<float>::digits == 24);
    static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
    constexpr float f = 0x1.12e0bep-30f, above = 0x1.12e0c0p-30f;
    constexpr double d = 0x1.12e0be826d695p-30, below = 0x1.12e0be826d694p-30;
    pivot_boundary("float 3x13", 0x1.c314eap-36f, 3, 13, f, above);
    pivot_boundary("float 3x19", 0x1.34a286p-36f, 3, 19, above, f);
    pivot_boundary("double 3x7", 0x1.a2dc9003b2e99p-35, 3, 7, below, d);
    pivot_boundary("double 5x3", 0x1.2533fe68fd3d2p-34, 5, 3, d, below);
}

int main(int argc,char**){
    if(argc>1){Matrix::Matrix<int> singular(2,2);singular[0][0]=1;singular[0][1]=2;singular[1][0]=2;singular[1][1]=4;
        try{auto result=singular.Inverse();std::cout<<"UNEXPECTED_RETURN "<<result[0][0]<<'\n';return 2;}
        catch(const std::runtime_error&){std::cout<<"INTEGER_SINGULAR_REJECTED\n";return 0;}}
    integer_inverse_contract();
    floating_inverse_thresholds();
    pivoted_inverse_thresholds();
    fixtures<float>("float");fixtures<double>("double");fixtures<int>("int");
    check(!close(std::numeric_limits<double>::quiet_NaN(),1.0),"checker_nan");
    check(!close(std::numeric_limits<double>::infinity(),1.0),"checker_positive_infinity");
    check(!close(-std::numeric_limits<double>::infinity(),1.0),"checker_negative_infinity");
    check(!close(2.0,1.0),"checker_finite_mismatch");check(close(0.0,0.0),"checker_zero");
    std::cout<<"RESULT passed="<<passed<<" failed="<<failed<<'\n';return failed?1:0;
}
