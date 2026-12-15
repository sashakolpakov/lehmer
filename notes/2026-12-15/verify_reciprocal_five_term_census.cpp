// Compile with C++17, MPFR, and FLINT 3. See the companion note for the certificates.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
#include <mpfr.h>
#include <gmpxx.h>
#include <stdexcept>
#include <string>
#include <flint/fmpz.h>

#include <flint/fmpz_poly.h>

#include <flint/fmpz_poly_factor.h>

struct Host { int u, v, a, b; };
constexpr int scale_bits = 25;
constexpr int scale = 1 << scale_bits;
constexpr int log_units = 256;
constexpr int mantissa_bits = 9;
constexpr int mantissas = 1 << mantissa_bits;

// For positive numerator z, returns an integer at most 256 log2(z/scale).
class LogTable {
    std::array<int, mantissas> fractions;
public:
    LogTable() {
        mpfr_t value;
        mpfr_init2(value, 80);
        for (int j=0; j<mantissas; ++j) {
            mpfr_set_ui(value, mantissas+j, MPFR_RNDN);
            mpfr_div_2ui(value,value,mantissa_bits,MPFR_RNDN);
            mpfr_log2(value,value,MPFR_RNDD);
            mpfr_mul_ui(value,value,log_units,MPFR_RNDD);
            fractions[j]=mpfr_get_si(value,MPFR_RNDD);
        }
        mpfr_clear(value);
    }
    int lower(unsigned z) const {
        const int e=31-__builtin_clz(z);
        const unsigned significand=e>=mantissa_bits ? z>>(e-mantissa_bits) : z<<(mantissa_bits-e);
        return log_units*(e-scale_bits)+fractions[significand-mantissas];
    }
};

// For dyadic q, every angle i/q in cos(pi i/q) is exactly representable.
// Return lower fixed-point approximations with absolute error at most two units.
std::vector<int> cosine_table(int q) {
    std::vector<int> result(2*q);
    mpfr_t x;
    mpfr_init2(x, 80);
    for (int i=0; i<2*q; ++i) {
        mpfr_set_ui(x,i,MPFR_RNDN);
        mpfr_div_ui(x,x,q,MPFR_RNDN);
        mpfr_cospi(x,x,MPFR_RNDD);
        mpfr_mul_2ui(x,x,scale_bits+1,MPFR_RNDD);
        result[i]=mpfr_get_si(x,MPFR_RNDD);
    }
    mpfr_clear(x);
    return result;
}

bool excludes(const Host h, int q, const std::vector<int>& cosines, const LogTable& logs, int threshold) {
    const int mask=2*q-1;
    int total=0;
    int ua=h.u, va=h.v;
    for (int j=0; j<q/2; ++j) {
        const int approx=h.b*scale+cosines[ua&mask]+h.a*cosines[va&mask];
        const int lower=std::abs(approx)-2*(1+std::abs(h.a));
        if (lower<=0) return false;
        total+=logs.lower(lower);
        ua+=2*h.u;
        va+=2*h.v;
    }
    // Both slopes round upward: 6^256 < 5^256 * 2^68; 61^256 < 50^256 * 2^74.
    return 2*total > 2*h.u*log_units+threshold*q;
}

using Z = mpz_class;
using Q = mpq_class;

// Count sign changes of the reciprocal trace polynomial around consecutive rational nodes.
int trace_sign(const std::vector<Z>& poly, const Q& x) {
    const int m=(poly.size()-1)/2;
    Q prev=2, cur=x, value=poly[m];
    for (int j=1; j<=m; ++j) {
        value+=poly[m+j]*cur;
        Q next=x*cur-prev;
        prev=cur; cur=next;
    }
    return sgn(value);
}

bool measure_at_most(const std::vector<Z>& poly, const Q& bound) {
    const int d=poly.size()-1;
    if (d%2 || !std::equal(poly.begin(),poly.end(),poly.rbegin()))
        throw std::runtime_error("unexpected nonreciprocal factor");
    int variations=0, last=trace_sign(poly,-2);
    for (int j=-127; j<=128; ++j) {
        Q node(j,64); node.canonicalize();
        const int sign=trace_sign(poly,node);
        if (!sign) throw std::runtime_error("a rational node is a trace root");
        if (sign!=last) ++variations;
        last=sign;
    }
    if (variations!=d/2-1) throw std::runtime_error("trace needs different isolating mesh");
    // The degrees establish exactly one exterior root once it is bracketed.
    for (int direction: {-1,1}) {
        int near=trace_sign(poly,2*direction);
        if (near!=trace_sign(poly,3*direction)) {
            const int side=trace_sign(poly,direction*(bound+1/bound));
            return !side || near!=side;
        }
    }
    throw std::runtime_error("no exterior trace interval");
}

// Fraction-free symmetric Levinson recursion. At step k the prediction variance
// is D_k/D_(k-1), and D_(k-1) clears all current prediction coefficients.
Q gram_ratio(const std::vector<Z>& poly) {
    const int d=poly.size()-1;
    std::vector<Z> covariance(d+1);
    for (int j=0; j<=d; ++j)
        for (int t=j; t<=d; ++t) covariance[j]+=poly[t]*poly[t-j];
    Z prev=1, det=covariance[0];
    std::vector<Z> pred{1};
    for (int k=1; k<d*d; ++k) {
        Z cross=0;
        for (int j=std::max(0,k-d); j<k; ++j) cross+=pred[j]*covariance[k-j];
        std::vector<Z> next(k+1);
        next[0]=det; next[k]=-cross;
        for (int j=1; j<k; ++j) {
            Z numerator=det*pred[j]-cross*pred[k-j];
            if (!mpz_divisible_p(numerator.get_mpz_t(),prev.get_mpz_t())) throw std::runtime_error("nonintegral Levinson coefficient");
            mpz_divexact(next[j].get_mpz_t(),numerator.get_mpz_t(),prev.get_mpz_t());
        }
        Z numerator=det*det-cross*cross;
        if (!mpz_divisible_p(numerator.get_mpz_t(),prev.get_mpz_t())) throw std::runtime_error("nonintegral Gram determinant");
        Z next_det;
        mpz_divexact(next_det.get_mpz_t(),numerator.get_mpz_t(),prev.get_mpz_t());
        prev=det; det=next_det; pred.swap(next);
    }
    Q result(det,prev); result.canonicalize();
    return result;
}

bool cyclotomic_and_print_remainder(const Host h, bool extended) {
    fmpz_poly_t f, factor;
    fmpz_poly_init(f); fmpz_poly_init(factor);
    fmpz_poly_set_coeff_si(f,0,1);
    fmpz_poly_set_coeff_si(f,h.u-h.v,h.a);
    fmpz_poly_set_coeff_si(f,h.u,h.b);
    fmpz_poly_set_coeff_si(f,h.u+h.v,h.a);
    fmpz_poly_set_coeff_si(f,2*h.u,1);
    fmpz_poly_factor_t factors;
    fmpz_poly_factor_init(factors);
    fmpz_poly_factor(factors,f);
    bool cyclotomic=true;
    for (slong j=0; j<factors->num; ++j) {
        fmpz_poly_factor_get_fmpz_poly(factor,factors,j);
        if (fmpz_poly_is_cyclotomic(factor)) continue;
        if (!cyclotomic || factors->exp[j]!=1) throw std::runtime_error("unexpected multiple noncyclotomic factors");
        if (cyclotomic) std::cout << "host " << h.u << ' ' << h.v << ' ' << h.a << ' ' << h.b << '\n';
        cyclotomic=false;
        std::cout << "factor " << factors->exp[j] << ' ';
        fmpz_poly_print_pretty(factor,"x");
        std::cout << '\n';
        const int d=fmpz_poly_degree(factor);
        if (d>32) throw std::runtime_error("remaining degree needs separate analysis");
        std::vector<Z> coeff(d+1);
        for (int k=0; k<=d; ++k) fmpz_get_mpz(coeff[k].get_mpz_t(),fmpz_poly_get_coeff_ptr(factor,k));
        const Q result=gram_ratio(coeff);
        if (!extended) std::cout << "measure_at_most_six_fifths " << measure_at_most(coeff,Q(6,5)) << ' ';
        if (d==2*h.u) {
            std::cout << "irreducible_at_most_241_over_200 " << measure_at_most(coeff,Q(241,200)) << ' ';
        }
        const Q reference("29968795561458211947615/20148679502331732000352");
        if (result<reference || reference>=Q(61*61,50*50)) throw std::runtime_error("determinant comparison failed");
        std::cout << "ratio " << result << " attains_reference " << (result==reference) << '\n';
    }
    fmpz_poly_factor_clear(factors);
    fmpz_poly_clear(factor); fmpz_poly_clear(f);
    return cyclotomic;
}

int main(int argc, char** argv) {
    const bool extended=argc==2 && std::string(argv[1])=="extended";
    if (argc!=1 && !extended) throw std::runtime_error("expected no argument or extended");
    static_assert(sizeof(unsigned)==4);
    std::vector<Host> hosts;
    for (int u=2; u<=(extended ? 224 : 159); ++u)
        for (int v=1; v<u; ++v) if (std::gcd(u,v)==1)
            for (int a=(extended ? -5 : -4); a<=(extended ? 5 : 4); ++a) if (a && (extended || std::abs(a)>1 || u<70))
                for (int b=-7; b<=7; ++b) if (b) hosts.push_back({u,v,a,b});
    std::cout << "initial " << hosts.size() << std::endl;
    LogTable logs;
    for (int q: {64,256,1024,4096,16384,32768}) {
        const auto cosines=cosine_table(q);
        hosts.erase(std::remove_if(hosts.begin(),hosts.end(),[&](Host h){return excludes(h,q,cosines,logs,extended ? 74 : 68);}),hosts.end());
        std::cout << "after " << q << ' ' << hosts.size() << std::endl;
    }
    int count=0;
    for (Host h: hosts) if (cyclotomic_and_print_remainder(h,extended)) ++count;
    if (count!=20 || hosts.size()!=(extended ? 34u : 28u)) throw std::runtime_error("unexpected census totals");
    std::cout << "cyclotomic " << count << '\n';
}
