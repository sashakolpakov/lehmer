# How often a short power walk can enter a progression of smaller rank

Let \(x\in\mathbb F_p^\times\) be a root of the reduction of a primitive irreducible integral polynomial \(F\). Assume that a complex root \(\alpha\) is nonzero and nontorsion. Write \(d=\deg F,\ H=\ln M(F),\ Q=\ln p\) and \(d_*=\min_{b\ge1}[\mathbb Q(\alpha^b):\mathbb Q]\). Let \(P\) be any translate of a rank-\(r\) generalized arithmetic progression of volume \(V=\prod_{j=1}^r L_j\) in the prime field. An element may admit several representations. Put \(B=\ln((r+2)(r+1)!V)\). If
\[
         d_*>r,\qquad d(B+\ln k)+(n-1)H<Q,\qquad k\ge1,                \tag{1}
\]
then, for any fixed \(\epsilon_1,\ldots,\epsilon_k\in\{1,-1\}\),
\[
 \#\left\{(i_1,\ldots,i_k)\in[0,n)^k_{\mathbb Z}:
                  \sum_{\ell=1}^k\epsilon_\ell x^{i_\ell}\in P\right\}
       \le \exp(C s^5\ln(2s))\,n^{\lfloor k/2\rfloor},
       \qquad s=1+(r+1)k.                                               \tag{2}
\]
The constant \(C\) is absolute. The estimate holds at every prime satisfying (1) and permits repeated indices. For a fixed even \(k\) and a balanced choice of signs the exponent of \(n\) is attained at \(P=\{0\}\), by pairing each positive summand with a negative copy. The progression containing the sums may be chosen after the source and the prime. The one-step visit theorem treats general marks. The companion sparse-sums result exploits nonproportional multiplicative directions to bound the number of distinct values and to treat noncancelling tuples. [One-step bound](a-logarithmic-visit-bound-for-power-steps-in-every-fixed-rank-progression.md) · [Distinct sparse values in progressions](how-many-sparse-prime-sums-can-lie-in-one-short-progression.md)

## An equation for every visit

Partition the conjugates of \(\alpha\) by the equivalence relation that their ratio is a root of unity. There are \(d_*\) classes. Every positive power has at least this many distinct conjugate values, and a single common multiple of the finitely many torsion orders realizes equality. Choose \(r+1\) representatives \(\lambda_1,\ldots,\lambda_{r+1}\) from distinct classes. Each is nontorsion.

For a tuple counted by (2), denote the field sum by \(z\), fix an integral coordinate vector representing it in \(P\), and attach the vector
\[
       \left(1,\sum_\ell\epsilon_\ell\lambda_1^{i_\ell},
                 \ldots,\sum_\ell\epsilon_\ell\lambda_{r+1}^{i_\ell}\right).
\]
The span of all attached vectors has dimension at most \(r+1\). Indeed among any \(r+2\) augmented progression coordinate columns, take a minimal dependence and use its signed minors on independent rows. This gives integral coefficients \(b_j\) of one-norm at most \((r+2)(r+1)!V\), not all zero, with \(\sum b_j=0,\ \sum b_j z_j=0\bmod p\). The corresponding polynomial in the powers has degree at most \(n-1\) and one-norm at most \(k e^B\). If it is nonzero and fails to vanish at \(\alpha\), then \(p\) divides its nonzero integral resultant with \(F\), whose absolute value is at most \(\exp(d(B+\ln k)+(n-1)H)<p\). The leading coefficient of a nonmonic \(F\) is included in \(M(F)\). The resulting dependence thus holds in every coordinate of the attached vectors.

For a nonempty hit set there is consequently an equation
\[
               c_0+\sum_{\ell=1}^k\sum_{j=1}^{r+1}
                           \epsilon_\ell c_j\lambda_j^{i_\ell}=0
                                                                         \tag{3}
\]
common to all the tuples, with algebraic coefficients and with at least one nonconstant coordinate coefficient \(c_j\ne0\). Discard all zero terms. Partition the labeled terms at each solution into inclusion-minimal vanishing subsums. In each part divide by a specified term. If its size is \(a\), the \((a-1)\)-tuple of monomial ratios belongs to a multiplicative group of rank at most \(a\): only the integer exponents of the occurrences in this part can vary. Its relation is nondegenerate by minimality. The quantitative unit equation theorem bounds the number of possible ratio tuples by \(\exp(Ca^5\ln(2a))\), independently of the coefficients; at \(a=2\) the ratio is determined outright. There are at most \(s^s\) partitions. Since the sizes of the parts sum to at most \(s\), all partitions and ratio choices together cost at most the prefactor in (2). [Amoroso–Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27) · [Earlier use for sums equaling one residue](../../solved-conjectures/research/lehmer-mahler-measure/sparse-subsets-in-the-original-prime-cycle-window.md)

For fixed choices join two exponent positions if they occur in a common part. On an edge a prescribed ratio \(\lambda_j^{i_\ell}/\lambda_h^{i_{\ell'}}\) determines either exponent once the other is given. For an isolated vertex, a part containing one of its terms must also contain the constant or a second term from that vertex. In the first case a power of a nontorsion \(\lambda_j\) is prescribed. In the second a power of a nontorsion quotient \(\lambda_j/\lambda_h\), \(j\ne h\), is prescribed. Either case fixes the exponent itself. Thus each component of size at least two has at most \(n\) choices and each singleton at most one. There are at most \(\lfloor k/2\rfloor\) components of size at least two. This proves (2).

## The symmetric walk at the original prime

Give the steps \(\pm x^i\) independent fair signs and let \(i\) have any probability distribution \(\nu\) on the first \(n\) sites. Write \(T\) for this symmetric convolution operator, and \(N_{\rm eff}=1/\sum_i\nu(i)^2\). If (1) holds with \(k=2j\), then, for every translate of the progression, and every unit vector \(f\) in the spectral subspace \(|T|\ge a>0\),
\[
 \|T^{2j}1_P\|_\infty
     \le \exp(C s^5\ln(2s))N_{\rm eff}^{-j},\qquad
 \|1_P f\|_2^2
     \le \exp(C s^5\ln(2s))(a^2N_{\rm eff})^{-j},
                    \qquad s=1+2(r+1)j.                                \tag{4}
\]
For each choice of the signs, apply the same component proof with tuple weight \(\prod_\ell\nu(i_\ell)\). In a component of size \(l\ge2\) every exponent projection on its permissible lists is injective. Hölder gives total weight at most \(\|\nu\|_l^l\le\|\nu\|_2^l\). A singleton costs at most \(\|\nu\|_\infty\le\|\nu\|_2\). Dropping any constraints between components gives the first estimate after averaging the signs. The symmetric nonnegative kernel \(1_P T^{2j}1_P\) has row sums bounded by the first estimate. Schur's test bounds its operator norm, which is \(\|1_P T^j\|^2\); inverting \(T^j\) on the indicated spectral subspace gives the second estimate.

In particular, suppose \(n=\lceil C_0\ln p\rceil,\ \operatorname{ord}_p(x)\ge\kappa n\) with \(C_0,\kappa>0\) fixed, and the fair binary collision exponent divided by \(n\) tends to zero. The all-prime inverse gives a single marked nontorsion unit with \(H=o(1),\ d=o(n)\). The latter also follows from the rank term in its Gaussian inequality with parameter \(r=1\), whose modular error is \(o(n)\). For each fixed tested rank \(r\), eventually \(d_*>r\): if \(\beta=\alpha^b\) has degree at most \(r\), then \(\delta=N_{\mathbb Q(\alpha)/\mathbb Q(\beta)}(\alpha)\) obeys \(\delta^b=\beta^{d/\deg\beta}\), has degree at most \(r\), is nontorsion, and has \(\ln M(\delta)\le H\) by multiplying the conjugates in each fiber. Northcott gives a positive lower bound for that measure in bounded degree. [All-prime inverse for the actual fair list](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md)

Take any fixed \(r\) and allow **every** progression with \(dB\le Q/4\). For the uniform walk \(N_{\rm eff}=n\), any fixed \(\varepsilon>0\) and \(a\ge n^{-1/2+\varepsilon}\), the squared mass in (4) is \(O_{r,\varepsilon,A}(n^{-A})\) for every fixed \(A\). This holds on all these progressions and all such unit vectors simultaneously along every slow sequence just described. Quantitatively one can take any integer
\[
       1\le j\le\min\left\{\tfrac12e^{Q/(4d)},
                        c_{r,\varepsilon}
                        \left(\frac{\ln n}{\ln\ln(3n)}\right)^{1/4}
                    \right\}
\]
for all sufficiently large \(n\); then (4) gives at most \(\exp(-\varepsilon j\ln n)\). Both upper cutoffs tend to infinity. The estimates restrict how eigenvectors and short walks can concentrate near low-rank progressions at a slow mark. They do not exclude slow marks whose endpoints are dispersed across the prime field.

## Positive sums attaining the even-power bound

For every fixed \(j\ge1\), at the original width \(n=\lceil\log_2 p\rceil\) there are prime-field examples of (1) in which a single rank-one progression contains \(\gg_j n^j\) *different* sums of \(2j\) distinct powers, all with positive signs. Take the golden ratio \(\alpha=(1+\sqrt5)/2\). Its least power degree is two since its two conjugates have different absolute values. At any large split prime let \(x^2=x+1\), put \(m=\lfloor(n-1)/2\rfloor\), and take positive even \(u\le n/8\). The Lucas integer \(L_u=\alpha^u+\alpha^{-u}\) gives
\[
                         x^{m+u}+x^{m-u}=x^m L_u.
\]
Choose \(u\) on the multiples of a fixed even stride \(b\) with \(\alpha^b>4j\). Consecutive retained Lucas integers increase by a factor greater than \(2j\), since \(\alpha^u\le L_u\le2\alpha^u\). Their sums over \(j\) different \(u\)'s are all distinct by the largest differing summand. Each uses \(2j\) different original sites. All these integers are at most \(2j\alpha^{n/8}<p\), so the corresponding endpoints stay distinct in the single progression \(x^m[0,\lfloor2j\alpha^{n/8}\rfloor]\) modulo \(p\). Its volume gives \(d(B+\ln(2j))+(n-1)H\le (5/4)n\ln\alpha+O_j(1)<\ln p\) for large \(n\).

The split primes have density \(1/2\), and outside a set of relative dyadic density tending to zero their roots have order greater than \(\sqrt p\). For the fixed non-torsion unit, the norms of \(\alpha^t-1\) up to \(t=\sqrt X/(\ln X)^2\) first remove the small orders. The shifted-prime divisor estimate removes the remaining orders up to \(\sqrt{2X}\) on \(X<p\le2X\). Thus the example also occurs at high order on a positive proportion of every large prime dyad. Its conjugates share one rational multiplicative line modulo torsion, since their product is \(-1\). [Fixed-source order sieve](../../solved-conjectures/research/lehmer-mahler-measure/when-periodic-signs-detect-dense-zero-subsets-of-geometric-powers.md)
