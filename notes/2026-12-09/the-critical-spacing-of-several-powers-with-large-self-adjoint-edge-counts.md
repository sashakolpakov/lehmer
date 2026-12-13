# The critical spacing of several powers with large self-adjoint edge counts

Let $n=\lceil\log_2p\rceil$. Write $N_n(p,x)$ for the number, with multiplicity, of eigenvalues at least $\cos(\pi/(n+1))$ of the self-adjoint part of the zero-punctured affine difference walk at $x$. It is always at least one at this width for sufficiently large $p$. Take a list of at least two distinct prime exponents $r_i$, put $P_0=\prod_i r_i$, $b_i=P_0/r_i$, and $b=\max_i b_i$. An admissible $g\in\mathbb F_p^\times$ has $\operatorname{ord}(g^{r_i})>\sqrt p$ for all $i$. For a deterministic list depending only on $n$ set
\[
 Z_p=\max_g \min_i\frac{\ln N_n(p,g^{r_i})}{n},
\]
with value zero if there is no admissible multiplier.

Suppose $r_i>(\ln n)^5$ for every $i$ and $b\ln n/n\longrightarrow c\in(0,\infty)$. On a density-one set of primes,
\[
 Z_p=\max\big(\{0\}\cup\{\ln2-H(\gamma)-c\,d(\gamma):
                  \operatorname{Frob}_p\gamma=\gamma,\ \gamma\in\mathcal C_c\}\big)+o(1).
                                                                    \tag{1}
\]
Here $d(\gamma)=[\mathbb Q(\gamma):\mathbb Q]$, $H(\gamma)=d(\gamma)\mathrm h(\gamma)$ is logarithmic Mahler measure, and $\mathcal C_c$ is the finite Galois-invariant set of nontorsion algebraic units with $H\le\ln2$ and $d\le 2+2\ln2/c$. Frobenius is taken in its splitting field. The maximum is independent of the choice of conjugate of Frobenius. The limiting distribution over prime dyads is accordingly the distribution of the right side with a uniform Galois element. For two exponents one can use the first two primes above $c n/\ln n$. For any fixed $t\ge2$ one may take the first $t$ primes above $(cn/\ln n)^{1/(t-1)}$.

The critical value for a positive joint exponent is
\[
 c_* = \frac{\ln(2/\theta)}3 = 0.1373158\ldots,\qquad
                 \theta^3=\theta+1,\quad\theta>1.                         \tag{2}
\]
If $c<c_*$, a positive proportion of the primes in every sufficiently large dyad has $Z_p$ bounded away from zero. For $c\ge c_*$ the joint exponential rate tends to zero on density-one primes. There are stronger exclusions for $c>c_*$. For $c_*<c\le2c_*$, uniformly over admissible $g$ on the good primes,
\[
 \ln\min_i N_n(p,g^{r_i})\le n^{\,2c_*/c-1+o(1)}.                         \tag{3}
\]
If $c>2c_*$, at least one of the powers has exactly one eigenvalue in the band. The transition for a positive exponential rate is sharp; (3) does not assert a matching lower bound for rare individual edge modes.

## Upper bounds at a common prime

We use the [single-mark edge and degree estimates](the-sharp-worst-edge-count-at-the-binary-width.md#the-density-of-the-solution-lattice-and-the-second-half-of-the-degree-term), particularly the inequality following its shifted-window determinant (7). If $N_i=N_n(p,g^{r_i})\ge2$, its marked irreducible primitive integer polynomial has a nontorsion root $\alpha_i$, degree $d_i\ll n/\ln n$, and logarithmic measure $H_i=O(1)$. It can be chosen to satisfy
\[
  nH_i+\tfrac12 d_i(\ln n+\ln B_i)
       \le \ln(p/N_i)+O\big(n/(\ln n)^4+d_i\ln\ln n\big),                \tag{4}
\]
where $B_i\ge\min(d_i,\ln J_i)$, $J_i\ge2$, and $\ln J_i\ge\ln N_i-O(\ln n)$. The constants are absolute at our width. In particular $H_i\le\ln2+o(1)$, uniformly. The degree coefficient in (4) can be replaced by one times $d_i\ln n$, with the same form of error, if $N_i\ge p^\eta$ for fixed $\eta>0$. These statements allow nonmonic polynomials. The finite-group product estimate alone need not recover the degree term in (4).

We give the simultaneous lifting argument because both members can have very few eigenvalues. For every prescribed upper bound $V=X^{o(1)}$, outside $X^{o(1)}$ dyadic primes the following applies to all such marked powers with $r_i\le V$ at once. There are at most $\exp(O(n/\ln n))$ candidate polynomials, counting all the degrees and bounded conjugate multiplicities. Indeed all positive-leading primitive polynomials of fixed bounded Mahler measure satisfy the Dubickas–Konyagin $\exp(O(d))$ upper bound in degree $d$. This includes nonmonic polynomials. Use the two possible widths in the dyad. Fix a place of the algebraic closure above $p$ and choose a root of each marked polynomial reducing there to $g^{r_i}$, which is possible as the leading coefficients are bounded and prime to $p$. For every pair we have
\[
                            \alpha_i^{r_j}=\alpha_j^{r_i}.                 \tag{5}
\]
Indeed a nonzero difference, after clearing denominators by the leading coefficients raised to $r_i+r_j$, is an algebraic integer with log absolute norm bounded by $n^{O(1)}(1+V)$. This follows by multiplying its archimedean bounds over the at most $d_id_j$ embeddings, or by the absolute height inequality for a difference. A nonzero norm is divisible by only $X^{o(1)}$ dyadic primes. Summing over all pairs of candidate roots and exponents still costs $X^{o(1)}$. The comparison is made before choosing any $g$ or sublist. [Dubickas–Konyagin, Theorem (iii), pp. 327–328](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3) · [Earlier common-power argument for small binary supports](two-and-three-prescribed-prime-powers-at-the-square-root-of-the-word-length.md#a-common-unit-and-the-exact-degrees-of-its-radicals)

Assume all $N_i\ge2$. Equation (5) gives $\gamma=\alpha_i^{b_i}$ independent of $i$. In fact
\[
 [\mathbb Q(\alpha_i):\mathbb Q(\gamma)]=b_i,\qquad
 d_i=b_i d(\gamma),\qquad H_i=H(\gamma).                                \tag{6}
\]
To include nonunits, in any number field $K$ the group $K^\times/\mu(K)$ is free abelian: the unit group modulo roots of unity is free, and the image under finite valuations is a subgroup of a free abelian group and hence free. The resulting sequence splits. If the class of $\alpha_i$ is $t_i$ times a primitive class, its representative $\eta_i\in\mathbb Q(\alpha_i)$ satisfies $H(\eta_i)\le H_i/t_i$. Dobrowolski on units of degree at most $d_i$, and the lower bound $\ln2$ for the Mahler measure in logarithms of a nonunit, give $t_i\ll (\ln(3n))^3$. For $i\ne j$ the relative norm $a_i$ of $\alpha_i$ to $\mathbb Q(\gamma)$ satisfies $a_i^{b_i}=\gamma^{e_i}=\alpha_j^{b_j e_i}$ where $e_i=[\mathbb Q(\alpha_i):\mathbb Q(\gamma)]$. In $\mathbb Q(\alpha_j)^\times/\mu$ this implies $r_j\mid b_j e_i t_j$. Since $r_j$ divides neither $b_j$ nor $t_j$, it divides $e_i$. All the distinct primes in $b_i$ divide $e_i\le b_i$. The height identity then follows from the power rule for absolute height. The unit assumption is recovered whenever $H(\gamma)<\ln2$.

For (1) it suffices for the upper bound to consider a subsequence with $\min_i\ln N_i/n$ bounded below by a positive constant. The full degree coefficient and (6), applied at the index with $b_i=b$, give
\[
  n^{-1}\ln\min_i N_i \le \ln2-H(\gamma)-(b\ln n/n)d(\gamma)+o(1).       \tag{7}
\]
Hence $d(\gamma)$ is bounded as in $\mathcal C_c$ and $H(\gamma)<\ln2$. Its reduction is $g^{P_0}$. Good primes separate distinct conjugates of the fixed finite set, so Frobenius at our chosen place fixes $\gamma$. This proves the upper bound in (1). The case of a joint exponent tending to zero needs no source assignment for (1).

More generally, without prescribing the list in advance, (4)–(6) show simultaneously outside the same $X^{o(1)}$ exceptions that if all $N_i\ge2$, then
\[
                 b\ln n/n\le2c_*+o(1).                                  \tag{8}
\]
Indeed $\ln B_i\ge\ln(\ln2)$ and the error in (4) is $o(n)$. At the index of largest $b_i$ this bounds $b\ln n/n$ by $2(\ln2-H(\gamma))/d(\gamma)+o(1)$, which is at most $2c_*+o(1)$ by (2), including nonunits. If $b\ln n/n\to c>c_*$ and the joint count has logarithm at least $n^a$ along a subsequence, $0<a<1$, then at this same index $d_i\ge b\asymp n/\ln n$, so $\ln B_i\ge(a-o(1))\ln n$. This strengthens the last upper bound to $2c_* /(1+a)+o(1)$, proving (3). Positivity of the first spectral mode gives the assertion for $c>2c_*$. These exclusions accommodate a growing number of prescribed or selected distinct prime directions.

## A single set of true binary lanes supplies the matching edge counts

Remove the primes dividing the discriminants of the fixed finite list, and the primes with any listed fixed source reducing to order at most $\sqrt p$. Among primes with degree-one reductions the latter exceptional characteristics have density zero: the short-order norm product and Ford's estimate for the intermediate divisors of $p-1$ apply to each fixed unit. Also omit the primes with $r_i\mid p-1$ for any prescribed $r_i$. There are at most two lists on each dyad (they depend only on $n$), every $r_i\le b=O(n/\ln n)$ and their number is $O(\ln n)$. Brun–Titchmarsh bounds the omitted proportion by $O(\sum_i 1/r_i)=o(1)$. [Fixed-unit high orders and the divisor-interval estimate](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)

Given a fixed Frobenius root $\gamma$ of the finite list, write $z$ for its reduction. Take $g^{P_0}=z$ using the inverse of $P_0$ modulo $p-1$. All $x_i=g^{r_i}$ have the same order as $z$ and $x_i^{b_i}=z$. At one of them write $b'=b_i$, $j=n+\lceil n/\ln n\rceil$ and $\delta=1/(n\ln n)$. Use the direct sum of $b'$ additive copies of $\mathbb Z[\gamma]$, mapping $(a_t)_{t<b'}\mapsto\sum_t x_i^t\bar a_t$ onto $\mathbb F_p$. The physical powers at $x_i$ are images of $\gamma^h$ in the corresponding copy for the site $t+b'h$. In the native dual each lane has length $j_t\in\{\lfloor j/b'\rfloor,\lceil j/b'\rceil\}$, and the $b'$ coordinates vary independently under Haar probability. In one lane the set of characters with all these phases in absolute value $\le\delta/2$ has measure at least $c_\gamma\delta^{d(\gamma)}e^{-j_tH(\gamma)}$. This is the two-end box bound in the [single-source attainment proof](the-sharp-worst-edge-count-at-the-binary-width.md#attainment-and-binary-growth). Here $j_t\to\infty$ uniformly in the lanes because $b'\le b=O(n/\ln n)$. Thus the product measure is at least $c_\gamma^{b'}\delta^{b'd(\gamma)}e^{-jH(\gamma)}$.

Average the intersection of translates of this set with the $p$ prime characters, then subtract one point of a maximizing intersection. At least $p c_\gamma^{b'}\delta^{b'd(\gamma)}e^{-jH(\gamma)}$ prime characters have all $j$ phases in the arc of radius $\delta$. When this is exponentially large, removal of the zero character and greedy separation leave a factor at worst $O(j)$ fewer disjoint $j$-vertex paths with an unused vertex between paths. Their positive Dirichlet sine vectors have Rayleigh quotient at least $(1-O(\delta^2))\cos(\pi/(j+1))>\cos(\pi/(n+1))$: the difference between the two cosine levels is of order $1/(n^2\ln n)$, while $\delta^2=o(1/(n^2\ln n))$. There are no cross terms, and the single deletion costs at most one dimension. Uniformly on this fixed finite list it follows that
\[
 \frac1n\ln N_n(p,x_i)\ge
 \big(\ln2-H(\gamma)-(b_i\ln n/n)d(\gamma)\big)_+-o(1)                  \tag{9}
\]
at every selected power. The floors, the $c_\gamma^{b'}$ factors and the extra $b'd\ln\ln n$ cost are $o(n)$. For the case where the purported exponential lower bound is nonpositive, $N_n\ge1$ suffices. The same $g$ works simultaneously for every $i$; no product or independence of the different spectral observations has been assumed. Maximizing over fixed Frobenius roots proves (1), and finite Chebotarev proves the dyadic law.

## Evaluation of the critical constant

In fact $c_* =\sup_\gamma (\ln2-H(\gamma))/d(\gamma)$ over nontorsion algebraic numbers. Nonunits contribute at most zero. At $d\ge6$ one has $\ln2/d\le\ln2/6<c_*$. In odd degrees $3,5$ the minimal unit polynomial is nonreciprocal, since a reciprocal or anti-reciprocal polynomial of odd degree has a root at $1$ or $-1$. Smyth's theorem gives $H\ge\ln\theta$, attained by $T^3-T-1$. A quadratic nontorsion unit has measure at least the golden ratio, by inspecting $T^2+aT\pm1$; its quotient is strictly below $c_*$. Degree one has no nontorsion unit. [Smyth's theorem](https://arxiv.org/abs/math/0701397)

A nonreciprocal quartic also obeys Smyth's bound. A reciprocal quartic unit has monic minimal polynomial $T^4+aT^3+bT^2+aT+1$ after normalization; the anti-reciprocal case has a rational root. Set $Q(X)=X^2+aX+b-2$ for $X=T+T^{-1}$. If $H\le0.15$, its two trace roots have real parts in $[-2\cosh(0.15),2\cosh(0.15)]$. If they are nonreal, their imaginary parts have magnitude at least $1/2$ by the nonzero integral negative discriminant, whereas the reciprocal pair gives magnitude at most $2\sinh(0.15)<1/2$. If the traces are real, nontorsion requires one to lie outside $[-2,2]$ by Kronecker. Write its sign as $e\in\{1,-1\}$. Then $0<|Q(2e)|\le(2\cosh(0.15)-2)(2\cosh(0.15)+2)<1$, again impossible. Thus $H>0.15>\ln2-4c_*$. This proves (2). Complete splitting for the plastic unit gives the positive dyadic proportion below $c_*$.
