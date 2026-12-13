# When the endpoint and two period histograms recover the middle bit

Use the same two period histograms $F$ at $n=2r+1+w$, $0\le w<r$. At a prime $p$ and a multiplier $y$ of order greater than $r+1$, knowledge of $F$ and of the ordinary endpoint determines the bit $b_{2r}$ for **all input words** if and only if
$$
             (1-y)^{-1}\notin S_w(y).
$$
Here $S_w(y)$ is the ordinary set of binary sums of the first $w$ powers. There are pairs of marks of the same large exact order with identical ordinary word distributions up to translation at **every** width, for which the first failures of this bit test occur at widths $10$ and $(\ln p-8\ln\ln p)/\ln\tau+O(1)$, respectively, in the free digits. Here $\tau$ is Lehmer's degree-ten Salem number. This gives an arithmetic distinction between multipliers even if one knows all their ordinary difference-set Cayley spectra.

## All possible collisions with the same two histograms

With $P=(T^r-1)(T^{r+1}-1)$ and $L=P/(T-1)$ every possible difference $D$ between two such words has the following form, by subtracting the common remainder in the histogram formula:

* For equal middle bits, $D=P U$, where $U=\sum_{j<w}u_jT^j$ is ternary, and no two neighboring coefficients are both $1$ or both $-1$.
* For opposite bits, orient the difference towards the word with middle bit one. Then $D=L+P U=L[1+(T-1)U]$ for an arbitrary **binary** $U$ of width $w$.

Both lists are exact. In the first case the high coefficients of $D$ are $u_j$ and the middle coefficients are $-u_{j-1}-u_j$. In the second case low coefficients through $w-1$ are $-1+u_j$, which forces the high bits of the difference to be binary. At degree $r$ the middle coefficient is $-u_0$ and at $r+j$ for $1\le j\le w$ it is $1-u_{j-1}-u_j$, using zeros outside the free range. All other coefficients remain ternary. In either case each listed ternary difference is realized by using its positive and negative parts as two binary words. Its two histograms agree because $L$ divides it. Since $L(y)$ and $P(y)$ are nonzero, the second list gives the claimed middle-bit test. The same calculation shows that even before the endpoint is known the middle bit can be ambiguous on at most $(3/4)^w$ of all fair words. Indeed when both phases occur the invariant low remainder $v_j=b_j+b_{2r}-b_{2r+1+j}$ lies in $\{0,1\}$ for every $j<w$. Given the middle bit, this excludes one of four configurations on each of $w$ independent pairs of sites. [Histogram formula and collision counts](which-multipliers-decode-every-pair-of-period-histograms.md)

## One algebraic unit for the complete table at a prime

Set $n=\lfloor\log_2 p\rfloor$ and $r=\lceil n/3\rceil$. On a density-one set of primes, **every** $y$ of order $>p^{1/3}$ has this alternative. Either all distinct words in each common histogram have distinct endpoints, or there is one nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes at $y$ modulo $p$, with the following properties:

1. On every histogram at once, the entire equality partition of the ordinary endpoints is exactly the same at $y$ and at $\alpha$.
2. The same $\alpha$ preserves the full ordinary equality partition on unrestricted binary words of width $w$ as well.

This requires no assumption that the ordinary support is small. For the proof, on the dyad $2^n\le p<2^{n+1}$ take the two lists of nonzero test polynomials $U$ and $1+(T-1)U$ above. Remove initial monomials and leading signs, then list all their monic irreducible factors. There are at most $(1+\sqrt2)^{w+o(w)}$ factors. Indeed the number of length-$w$ ternary strings avoiding $++$ and $--$ is $O((1+\sqrt2)^w)$: the transition on counts ending in zero or nonzero is given by the rows $(1,1)$ and $(2,1)$. The binary family has at most $2^w$ members. All polynomials after normalization have constant coefficient $\pm1$, degree $O(n)$, and Mahler measure $O(\sqrt{n+1})$ by the coefficient mean-square bound. The same estimates hold for their individual factors.

Make a second list of the at most $O(n3^w)$ irreducible factors of the nonzero differences of unrestricted word polynomials of width $w$, with the same normalization. Exclude the prime divisors of resultants of distinct factors in the first list and of a factor in that list against a distinct factor in the second. Every resultant tested is a nonzero integer of log absolute value $O(n^2)$: for monic factors $A,B$ of degrees $a,b$ the product formula bounds it by $2^{ab}M(A)^bM(B)^a$. Consequently at most
$$
 (2^n)^{\frac13\log_2(3(1+\sqrt2))+o(1)}
$$
primes are lost in the dyad. The exponent is less than one. If a same-histogram ambiguity occurs, $y$ is therefore a root of exactly one marked factor in the first list. Every test in either list vanishes at $y$ precisely when this factor divides it over the integers. A root $\alpha$ of the factor has exactly these equalities. At the stated order the factor cannot be cyclotomic, since its conductor would be at most twice the square of its degree. Summing dyads proves the assertion.

## What an ordinary Cayley graph cannot detect about the mark

Let $T_p(y)$ be the least $w$ at which $(1-y)^{-1}\in S_w(y)$, for $y\ne0,1$. For any $y$ and any width $m$, replacing each bit at an odd site by its complement shows that
$$
 S_m(-y)=S_m(y)-\sum_{\substack{i<m\\i\text{ odd}}} y^i.
$$
This translates the full fair endpoint law, including all multiplicities. In particular the ordinary jumps $S_m(y)-S_m(y)$ and the spectra of the associated Cayley graphs, including with the fair difference weights, agree at $y$ and $-y$.

For any fixed real Salem number $1<\beta<\sqrt2$ of degree $d$, let $y$ be any reducing root at a sufficiently large prime. For a binary polynomial $U$ of width $w$, $Q(T)=1+(T-1)U(T)$ is positive at $\beta$. Its norm is a nonzero integer. At the expanding real conjugate $|Q(\beta)|\ll_\beta\beta^w$, at the contracting conjugate the bound is constant, and at each unit-circle conjugate it is at most $1+2w$. If $Q(y)=0$ then $p$ divides this norm, so $p\ll_\beta\beta^w(1+w)^{d-2}$. This gives
$$
 T_p(y)\ge (\ln p-(d-2)\ln\ln p)/\ln\beta-O_\beta(1).
$$
For the inversion one may restrict to $w\le2\ln p/\ln\beta$, since larger widths already satisfy the lower bound. The matching upper bound follows from the complete-coverage estimate for ordinary binary sums at every degree-one reduction of a fixed Salem number in this range. [Coverage at the volume threshold, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)

For $\beta=\tau$ write
$$
 f(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
$$
The explicit identity
$$
 f(-T)=1+(T-1)(T+T^2+T^4+T^6+T^9)
$$
gives $T_p(-y)\le10$. The finite list of smaller-width tests consists of nonzero polynomials of degree below ten. None vanishes at $-\tau$ by irreducibility, so their nonzero norms exclude just finitely many primes, uniformly over the reducing root. Thus $T_p(-y)=10$ at every sufficiently large reducing prime. [Lehmer's Salem number and polynomial](https://mathworld.wolfram.com/SalemConstants.html)

The two marks can have the same exact order above $p^{1/3}$ at a positive density of primes. At $p=89$ the root $74$ of $f$ is a nonsquare, since $74^{44}=-1$ in the field, and $89\equiv1\pmod4$. The discriminant of $(T^2+1)f(T^2)$ is $2$ modulo $89$, so the prime is unramified in its splitting field. Its Frobenius fixes $i$, a root $y$ of $f$, and interchanges the two square roots of that $y$. These are conditions on the permutation action on the roots and are preserved under conjugacy. Chebotarev gives a positive density of primes with this Frobenius class. At each, choose the corresponding nonsquare $y$ with $f(y)=0$. Its order has the same power of two as $p-1$, hence is divisible by four and equals the order of $-y$. In $[X,2X)$, the prime divisors of the nonzero norms of $\tau^j-1$ for $1\le j\le(2X)^{1/3}$ exclude $O_\tau(X^{2/3})$ primes, since each log norm is $O_\tau(j+1)$. All remaining such orders are greater than $p^{1/3}$. At the natural free width $w=n/3+O(1)$ the positive mark determines the middle bit on every histogram and the negative mark fails that test on at least one. The example distinguishes a single specific bit; the two marks still have the same ordinary support-size growth.

Exact enumeration compared the middle-bit criterion with direct grouping of all words by their two histograms and endpoint in 1,894 prime, period, width and multiplier cases. It found 48 cases in which some endpoint and histogram admit both middle-bit values. Polynomial expansion verifies the degree-ten identity, and modular arithmetic at 89 verifies the stated Frobenius witness.
