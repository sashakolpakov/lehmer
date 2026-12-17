# Forty-six binary digits of the score ratios away from 31

For a minimal polynomial $`P`$ of a nontorsion algebraic unit let $`P^{[n]}`$ raise its roots to the $`n`$th power with multiplicity. Write $`G_n=\min_P 2^{\deg P}\|P^{[n]}\|_1`$, let $`T_n`$ be the score of the degree-ten Lehmer polynomial $`P_0`$, and put $`u_n=G_n/T_n`$. Consider the series

~~~math
 W(Q)=\sum_{\substack{n\ge4096\\31\nmid n}}u_n Q^n .
~~~

The restriction to indices prime to 31 is the coefficientwise product with the rational series $`Q/(1-Q)-Q^{31}/(1-Q^{31})`$. It is also the support of the exponents in the discriminant quotient $`\Delta(z)/\Delta(31z)`$. [Level-31 product and its parity filter](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

**Theorem.** The series $`W`$ has coefficients in $`\mathbb Z_2`$. For every $`n\ge4096`$ prime to 31,

~~~math
 u_n\equiv\mathbf1_{G_n=T_n}\pmod{2^{46}} .
~~~

At higher precision, the infimum $`h=\inf_P\ln M(P)`$ is attained exactly when $`W\bmod 2^k`$ has infinitely many nonzero coefficients for some fixed integer $`k\ge1`$. In that case an attaining polynomial has degree at most $`k+9`$ for every such $`k`$, and $`h>0`$. Equivalently, attainment means that $`W`$ lies outside the Tate algebra $`\mathbb Q_2\langle Q\rangle`$, or that its series at $`Q=1`$ fails to converge in $`\mathbb Q_2`$. The unrestricted integer score series has a related Tate-algebra characterization. Here the denominator is the actual benchmark score, and the fixed set of indices also reads exact benchmark equalities. [Tate criterion and valuation bound for integer scores](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md#attainment-from-the-2-adic-sizes-of-the-integer-coefficients)

## The degree cutoff and the residue

Modulo two the coefficient norm of $`P_0^{[n]}`$ equals its value at one. The two irreducible factors of $`P_0\bmod2`$ have degree five and their roots have order 31. Thus $`v_2(T_n)=10`$ whenever $`31\nmid n`$. At every ordinary $`n\ge4096`$ the minimum through degree 19 equals $`T_n`$, by the low-degree catalogue and the explicit score comparison. A strict winner of degree $`d\ge20`$ satisfies

~~~math
         2^d M(P)^n\le G_n\lt T_n\le 2^{20}M(P_0)^n .
~~~

It follows that $`M(P)<M(P_0)`$. The published minima for primitive irreducibles in even degrees through 54 exclude this, and Smyth's bound excludes nonreciprocal polynomials. Reciprocal irreducibles of odd degree have a root at one or minus one. The primitive catalogue suffices since a substitution $`R(X^t)`$ has the same measure as its lower-degree $`R`$. Hence $`d\ge56`$. This deduction uses the bounded-degree results alone. The factor $`2^d`$ in the score now gives $`v_2(u_n)\ge56-10=46`$ at every strict decrease. At equality $`u_n=1`$. [Ordinary-width comparison from 4096](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) · [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's bound](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7)

In particular $`W\odot W\equiv W\pmod{2^{46}}`$, where $`\odot`$ multiplies coefficients at equal indices. At the indices used in the level-31 product, let $`w_m=u_{4096m}`$ if $`31\nmid m`$ and zero otherwise. Then $`w_m\equiv a_m\pmod{2^{46}}`$ for its original bit $`a_m=(G_{4096m}/1024)\bmod2`$. These indices also satisfy $`w_mw_{tm}\equiv w_{tm}\pmod{2^{46}}`$ for every positive integer $`t`$. Indeed a zero bit at a multiple of 31 persists. At every other zero bit the score decreases strictly. For $`t\ge2`$, the same winner gives $`G_{tn}\le2^{-d(t-1)}G_n^t`$ by the product of the $`t`$ rotated polynomials. Thus $`u_{tn}\le2^{20t-10-d(t-1)}u_n^t<1`$, proving persistence at these ordinary multiples. [Divisibility of missing indices](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization)

## Occurrence at fixed precision

If $`u_n\not\equiv0\bmod 2^k`$ at one of the retained indices, every winning degree is at most $`v_2(G_n)\le k+9`$. At infinitely many such indices only finitely many polynomials can occur. Their degrees are bounded, and testing $`P_0`$ bounds their log measures by $`\ln M(P_0)+20\ln2/n`$, hence also their integer coefficients. Some polynomial wins on an unbounded subsequence. Since $`G_n^{1/n}\to e^h`$ and the $`n`$th root of a fixed polynomial's score tends to its measure, that polynomial attains $`h`$. Its positive log measure follows from Kronecker's theorem. [Score root limit](approximating-the-raw-score-series-by-holomorphic-modular-forms.md#uniform-control-beyond-the-matched-coefficients)

Conversely suppose $`h`$ is attained in degree $`D`$. The integer-score valuation estimate cited above gives $`\#\{n\le N:v_2(G_n)\ge k+10\}\ll_D N2^{-c(k+10)}+1`$ with $`c=1/(2^{2D}-1)`$ and a constant depending on the finite candidate family. At most $`N/31`$ further indices are multiples of 31. Choosing $`k`$ sufficiently large leaves a positive lower density of indices where $`u_n`$ is nonzero modulo $`2^k`$. This proves the converse and the stated convergence criteria.

## Finite prime-field growth from one nonzero residue

Fix $`k\ge1`$ and $`B>0`$. One retained index $`n`$ with $`u_n\not\equiv0\bmod2^k`$ gives $`Y_N(x)\ge e^{c_{k,B}N}`$ for every prime $`p`$ and multiplier of order at least $`N=\lceil\log_2p\rceil\le Bn`$, where $`Y_N(x)`$ counts distinct subset sums of the first $`N`$ powers. Indeed let $`h_D>0`$ be the least log measure in degrees at most $`D=k+9`$. It exists by bounded-degree finiteness and Kronecker's theorem. The bounded winning degree gives $`\ln G_n\ge nh_D`$. For sufficiently small $`g=N^{-1}\ln Y_N(x)`$ the all-prime inverse supplies a nontorsion unit of degree $`d\ll Ng`$ and log measure $`H\ll g`$. Testing this unit yields

~~~math
     n h_D\le \ln G_n\le 2d\ln2+nH\ll(1+B)ng .
~~~

The inverse applies for all sufficiently large $`p`$, and the finitely many smaller primes are included by reducing $`c_{k,B}>0`$. At precision $`k\le46`$ the single nonzero residue gives $`G_n=T_n`$. The stronger bound $`Y_N(x)>e^{N/55}`$ then holds through $`N\le32n`$, and through $`N\le36n`$ when $`n`$ is sufficiently large. An unbounded set of nonzero residues at any one fixed precision remains to be proved. [Small-growth inverse](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) · [Explicit ranges at a certified width](ordinary-subset-growth-far-beyond-one-certified-score-width.md)
