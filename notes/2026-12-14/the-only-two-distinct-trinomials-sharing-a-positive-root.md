# The only two distinct trinomials sharing a positive root

Let $E_{n,u}(X)=X^n-X^u-1$ with $0<u<n$. Two distinct polynomials of this form have a common positive real root if and only if, in some order, they are
```math
                 X^{3g}-X^g-1,\qquad X^{5g}-X^{4g}-1
                         \qquad(g\ge1).
```
Their common positive root is the $`g`$th root of the positive solution of $x^3-x-1=0$. Consequently **three distinct trinomials of this form always include two with different positive roots**, with no bounds on their exponents. The same classification permits $u=0$ if the polynomials must be distinct. In that case $X^n-2$ is Eisenstein at two, its roots are nonunits, and its positive root determines $n$.

Campolina and Mailybaev proved a classification of these coincident roots above the cutoff $1.05$ and asked about removing the cutoff. The argument below works throughout $x>1$. Its algebraic input is Ljunggren's factorization theorem for signed trinomials, including arbitrary common divisors of the exponents. [Campolina and Mailybaev, Lemma 3 and Remark 2](https://arxiv.org/pdf/2005.14027#page=5) · [Ljunggren, Theorem 3](https://doi.org/10.7146/math.scand.a-10593) · [Boyd, Martin and Thom, Lemma 4.1](https://personal.math.ubc.ca/~gerg/papers/downloads/SVTD.pdf#page=10)

## The rational function determines the exponents

Each $E=E_{n,u}$ has a unique positive root, which lies between one and two. By Ljunggren it has one noncyclotomic irreducible factor $P$. All other factors are cyclotomic and reciprocal, since $E(1)=-1$. If two such trinomials share a positive root, they have the same $P$. Thus $`E^*/E=P^*/P`$ agrees as a rational function for the two trinomials, where the star reverses coefficients. Since $`E+E^*=-X^u-X^{n-u}`$, both give the same rational function
```math
                  \frac{X^u+X^{n-u}}{1+X^u-X^n}.
```

Its order at zero determines $g=\min(u,n-u)$. Its first coefficient is two if the two exponents in the numerator agree, in which case the trinomial is uniquely determined. Otherwise let $j$ be the larger of these two exponents. For fixed $g$ there can be only one $j$ in either orientation: at the common positive root $r$, the product $r^u(r^{n-u}-1)=1$ is strictly increasing in each of its two exponents. In particular, two distinct polynomials with the same positive root must have opposite orientations.

Write $x=X^g$, $y=X^j$, $z=X^k$, where $j,k>g$ and the two denominators are $1+x-xy$ and $1+z-xz$. Cross multiplication gives
```math
                y(1+z+x^2)=x^2+z(1+x^2).
```
The sums of the exponents of these three monomials on either side agree, counting multiplicity, so $3j=k+2g$. Hence $k>j$. The smallest exponent on the left is $j$ and on the right it is $\min(2g,k)$. Therefore $j=2g$ and $k=4g$. Conversely
```math
       X^{5g}-X^{4g}-1=(X^{3g}-X^g-1)(X^{2g}-X^g+1).
```
This proves both directions. In particular, among distinct trinomials their polynomial gcd contains a noncyclotomic factor exactly in the displayed case. Any such common factor would be the unique noncyclotomic factor of each and would contain both positive roots.

## A bound when the two positive roots are different

Let $b$ be a positive Salem number of degree $d$ and $h=\ln b\le\ln2$. Suppose two relations at $b$ have end polynomials $E_1,E_2$ of the form above. More explicitly write each relation as $X^{b_i}E_i(X)+P_i(X)$ with nonzero remainder, $G_i=b_i-\deg P_i\ge1$, and let $G=\min_i G_i$. In each block of $G_i$ consecutive exponents of $P_i$ assume the sum of absolute coefficients is at most $K\ge1$. For distinct $E_1,E_2$ outside the common-root pair,
```math
             G\ \le\ \frac{\ln(1+2K)}{h}
                           +\frac{4\ln(3/h)}{h^2}.                       \tag{1}
```
There is no dependence on the exponents of either trinomial. Geometric summation over successive blocks gives $|E_i(b)|\le\epsilon=K/(b^G-1)$. If $\epsilon>1/2$, the first term alone yields (1). Otherwise $b^n(1-b^{-(n-u)})=1+E_i(b)\le3/2$ for each triple. Hence $b^n\le(3/2)b/(b-1)\le3/h$ and the larger degree $N$ of the two trinomials satisfies $N\le h^{-1}\ln(3/h)$.

Let $r_1,r_2$ be their distinct positive roots. Each derivative is at least one on $[1,\infty)$, so $|r_1-r_2|\le2\epsilon$. The integral minimal polynomial $P$ of $r_1$ is monic and coprime to $E_2$ because $E_2$ has a unique positive root. Its Mahler measure is at most $M(E_1)\le\sqrt3$ by Parseval and Jensen. The nonzero resultant gives
```math
              1\le|\mathop{\mathrm{Res}}(P,E_2)|
                \le |E_2(r_1)|\,3^{N-1}(\sqrt3)^N .
```
On $[1,2]$ the derivative of $E_2$ is at most $N2^N$. It follows that $|r_1-r_2|\ge 1/(N(6\sqrt3)^N)$. Combining the two inequalities gives $b^G\le1+2KN(6\sqrt3)^N\le(1+2K)e^{4N}$, proving (1).

The leading constant in (1) can be reduced by working directly with the polynomial gcd. Its monic value $C$ is either $1$ or $X^{2a}-X^a+1$ for some positive $a$. Indeed all common factors are cyclotomic by the classification. At a unit-circle zero $z$ of $E_{n,u}$, $z^u$ is a primitive third root and $z^n$ a primitive sixth root, by $z^n=1+z^u$. With $g=\gcd(n,u)$ this forces $z^g$ to be a primitive sixth root. Conversely, whether such a $z$ solves the equation depends only on that sixth root, and the two primitive roots are complex conjugates. The derivative is nonzero there since $n>u$. Thus the cyclotomic part is $1$ or $\Phi_6(X^g)$. At a common zero of two such parts, with exponents $g_1,g_2$, the same order argument gives $z^{\gcd(g_1,g_2)}$ primitive sixth. Existence of a common root implies all roots of this last equation with either primitive sixth value are common. This proves the gcd description and $C(b)\ge1$.

Put $c=\deg C$, $n_i=\deg E_i$. The rational Bézout identity $U E_1+V E_2=C$ has a unique solution of degrees $\deg U<n_2-c$, $\deg V<n_1-c$ by coprimality after division. In the coefficient system the $q=n_1+n_2-2c$ columns are independent translations of the trinomials. Restrict to $q$ independent rows. Each column and the target column have Euclidean norm at most $\sqrt3$. The denominator in Cramer's rule has absolute value at least one and each numerator is at most $3^{q/2}$. All coefficients of $U,V$ are therefore bounded by $3^N$. If $\epsilon\le1/2$, evaluation at $b$ gives
```math
                    1\le C(b)\le 2N3^N b^N\epsilon .
```
Since $b^N\le3/h$ and $N\le T=\ln(3/h)/h$, this gives the stronger bound
```math
               G\le h^{-1}\ln\big(1+6K T 3^T/h\big).
```
It holds also when $\epsilon>1/2$ by the original window bound.

In particular fix $K$ and $\delta>0$. A gap
```math
             G\ \ge\ (48\ln3+\delta)\frac{(\ln d)^6}{(\ln\ln d)^5}
```
bounds the degree of all such Salem marks with $b\le2$ and hence gives a uniform positive fraction of original positions with distinct binary sums. Indeed $h>V_d=\tfrac14(\ln\ln d/\ln d)^3$ by Voutier, and the last upper bound at $V_d$ is $(48\ln3+o(1))(\ln d)^6/(\ln\ln d)^5$. In bounded degree there are finitely many monic unit polynomials of measure at most two. Their nontorsion positive Salem roots are separated from one. Keeping periodic positions with stride $l$ such that $b^l\ge2$ gives ordinary dissociation. At $b>2$ all positions work. For an eligible prime $p$ this transfers whenever the two signed relations lie among the first $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ powers of a multiplier of order at least $\lceil\log_2 p\rceil$ whose mark is $b$. Three distinct triples meeting the same gap and window-mass bounds guarantee the conclusion. Whether every remaining input supplies witnesses of this kind is open. [Voutier's bound](https://arxiv.org/abs/1211.3110) · [Signed lifting at the prescribed width](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix) · [Two explicit end triples on the same Salem input](two-strides-of-an-isolated-end-pattern-force-a-positive-subset-fraction.md#an-explicit-finite-bound-for-a-positive-salem-root)


## Distinct signed words of at most six terms at the same prime

At an eligible prime whose mark is a positive Salem root, normalize each signed zero word by shifting its lowest position to zero and making its highest coefficient positive. **Three distinct normalized words of at most six terms suffice to retain every 832nd position with distinct sums, or every 578th at the weighted cap.** Two distinct words already suffice unless one is exactly the other times $X^{2g}-X^g+1$ for some $g\ge1$. These assertions require no separate gap or residue-order hypothesis. All terms may occupy arbitrary positions in the prescribed prefix.

Indeed the single-word estimate gives $h>1/300$ unless the word has exactly six terms and is $`F=X^m E+\sigma E^*`$ for $E=X^n-X^u-1$ and $\sigma=\pm1$, the two triples separated by a largest spacing. This spacing is at least $d/5$. For a given $E$ and $b$, the word determines the unique possible $m,\sigma$, since $`E^*(b)=1-b^{n-u}-b^n<0`$ and $`b^m E(b)=-\sigma E^*(b)`$. If two distinct such ends share their positive root then $E'=CE$ for $`C=X^{2g}-X^g+1=C^*`$. Since $C(b)>0$, the second word has exactly the same $m,\sigma$ and is $CF$. Thus a single positive-root class gives at most two normalized words. Distinct positive roots give (1) with $K=3$ and $G\ge d/5$. [Single-word estimate and normalization](two-strides-of-an-isolated-end-pattern-force-a-positive-subset-fraction.md#a-single-signed-word-of-at-most-six-terms)

It follows that $h>1/1200$. For $h\le1/2$, (1) implies $d h^2\le5h\ln7+20\ln(3/h)\le25\ln(3/h)$. Put $d_0=400000000$. At $d_0$, $\ln d_0<20$, $\ln20>2.99$, and $V_{d_0}>1/1200$. Thus $d_0 V_{d_0}^2>277>25\ln3600$. The quantity $dV_d^2/\ln(3/V_d)$ increases thereafter. With $t=\ln d\ge19$, the logarithmic derivative of $V_d$ is at least $-3/t$ and the logarithmic derivative of the quotient is at least $1-9/t>0$. Since $h>V_d$, the displayed bound on $d h^2$ rules out $d\ge d_0$. For $16\le d<d_0$ the decrease of $V_d$ gives $h>1/1200$. For $d<16$ the bound $h\ge\ln2/(4d)$ suffices. Now $832/1200>\ln2$ and $578/1200>\ln((1+\sqrt5)/2)$ give the two percentages by periodic selection. The situation in which every signed collision has more than six terms is among the cases still open. [Voutier](https://arxiv.org/abs/1211.3110) · [Dimitrov](https://annals.math.princeton.edu/articles/22975) · [Weighted cap at the golden ratio](full-weighted-subset-bounds-below-the-golden-ratio.md)
