# Counting primitive returns in a window comparable to a reciprocal host

Let $f(X)=\sum_{i=0}^{k-1}e_i X^{a_i}$ have distinct exponents $0=a_0<\cdots<a_{k-1}=N$ and coefficients $e_i=\pm1$. Suppose it has just one distinct noncyclotomic irreducible factor $P$, possibly repeated. Let $\alpha$ be a root of $P$. Assume the displayed equality $f(\alpha)=0$ is primitive: no proper nonempty subsum of its assigned signed terms vanishes. Write $n>N$ for the width of the input power list. Count primitive signed returns of size $j$ on distinct sites, identifying translates but counting opposite signs separately. There are constants depending only on $k$ such that their number is at most

```math
               [C_k(1+n/N)^{k-1}]^{j}.                                  \tag{1}
```

If each $a_i$ is an integer combination of $r$ given directions with coefficients of magnitude at most $A$, the exponent $k-1$ can be replaced by $r$, with the constant depending also on $r,A$. Thus every symmetric signed pentanomial has exponent two. In particular the number is bounded by $C^j$ independently of degree and house whenever $k$ and $n/N$ are bounded. The theorem concerns returns inside the stated window. It permits reciprocal roots with many exterior conjugates and with unit-circle conjugates; the example below has both.

## A common multiplier for the two ends

Partition the consecutive gaps between the $a_i$ into small gaps and large gaps so that every large gap is at least $G$, every small gap is less than $G/(4k)$, and $G\ge c_k N$ with at least one large gap. Indeed start at the largest gap $g\ge N/(k-1)$ and inspect the $k-1$ disjoint intervals $[g/(4k)^s,g/(4k)^{s-1})$ for $1\le s\le k-1$. They contain at most $k-2$ of the gaps, so one interval is empty. Use its upper endpoint for $G$.

Let $L$ be the sum over the bottom cluster of small gaps, and $T$ the sum over the top cluster divided by $X^N$. Their supports lie in $[0,b]$ and $[-t,0]$, respectively, with $b,t<G/4$. The first gap leaving either cluster is large. Primitivity gives $L(\alpha)T(\alpha)\ne0$. Put $D=LT$ in the Laurent polynomial ring, and use $1,X,\ldots,X^{N-1}$ as a basis of the quotient by $f$. This is a basis also in the Laurent ring since both end coefficients are units.

Multiplication by $D$ has a sparse reduction rule for every monomial $X^i$ with $i\ge0$:

- For $i\ge N-b$, expand $L$ first. For a term with exponent $j=i+\ell\ge N$ replace $T X^j$ by $-X^{j-N}(f-X^N T)$. All resulting exponents are nonnegative and at most $j-G\le i+b-G$. When $j<N$, retain $T X^j$; all its sites lie in the basis because $N-b-t>0$.
- For $0\le i<t$, expand $T$ first. For a term with $j=i+t'<0$ replace $L X^j$ by $-X^j(f-L)$. The resulting sites are nonnegative and at most $N-1$. For $j\ge0$ retain $L X^j$, which stays in the basis.
- For $t\le i<N-b$, all terms of $D X^i$ already lie in the basis.

It follows that the basis interval is invariant under this representation of multiplication by $D$. Sites at or above $N$ move down by at least $G-b$. After $K=O_k(1+w/N)$ passes, every site in $[0,w)$ has reached the basis. Each pass changes its position by a sum or difference of at most a fixed number of original exponents $a_i$, as is seen directly from the displayed rules. Consequently the final representative of $D^K X^i$ is supported in $i+\Omega$, where $\Omega$ lies in the set of sums $\sum_{i=1}^{k-1} m_i a_i$ with $|m_i|\le C_k K$. The cardinality of $\Omega-\Omega$ is $O_k((1+w/N)^{k-1})$. In the specified $r$ directions it is $O_{k,r,A}((1+w/N)^r)$.

## Removing cyclotomic factors within the same width bound

Let $P$ have multiplicity $m$ in $f$. Every nonzero root of $f$ has multiplicity at most $k-1$, by applying the first $k$ powers, starting with the zeroth, of $`X\,d/dX`$ and the Vandermonde determinant on the $k$ exponent positions. Write $q_k$ for twice the product of the primes at most $k$. For each torsion root $\zeta$ of $f$, choose a minimal vanishing subsum. Mann's theorem gives $\zeta^{q_k(a_i-a_j)}=1$ for a pair of distinct sites in that subsum, allowing their signs. The polynomial

```math
            C=\prod_{i>j}(X^{q_k(a_i-a_j)}-1)^{k-1}
```

therefore contains every cyclotomic factor of $f$ with its full multiplicity and has no nontorsion zero. Its degree is $O_k(N)$ and its exponents are bounded combinations of the $a_i$. Take $B=C X f'(X)$. At every root of $P$ its multiplicity is exactly $m-1$. Hence for every rational polynomial $W$,

```math
                         f\mid B W \quad\Longleftrightarrow\quad P\mid W .
```

This criterion is still true after multiplying $BW$ by $D^K$, since $D(\alpha)\ne0$. [Mann's theorem on relations between roots of unity](https://doi.org/10.1112/S0025579300005210)

Apply the preceding rules with $w=n+\deg B$ to each monomial of $B X^i$. The resulting representative of $D^K B X^i$ is supported in $i+\Omega'$ with $|\Omega'-\Omega'|\le C_k(1+n/N)^{k-1}$, or the stated $r$-direction bound. Here $\Omega'=\mathrm{supp}(B)+\Omega$, and the bounded directions for $B$ preserve the same power.

Join two input sites when their translated output sets intersect. The degree is at most $|\Omega'-\Omega'|$. If $W(\alpha)=0$, the sum of its signed basis representatives is zero. Distinct graph components have disjoint basis supports, so a return splits into a signed return on each component by the divisibility criterion. Consequently a primitive return is connected. In a graph of maximum degree $\Delta$, the number of connected $j$-sets containing a prescribed site is at most $4^{j-1}\max(1,\Delta)^{j-1}$: enumerate rooted ordered tree shapes and choose each successive neighbor. For normalized inputs the site zero is prescribed, and there are at most $2^j$ orientations on a support. This proves (1).

More generally, if there are other noncyclotomic factors, the same proof works with any polynomial $B$ for which $f\mid BW$ exactly when $P\mid W$, whose width is $O_k(N)$ and whose exponents are uniformly bounded combinations of the host directions after an overall shift. The one-factor hypothesis supplies such a polynomial automatically.

## A bound independent of window width

For the original one-factor hypothesis a primitive return can be placed in a shorter window depending on its own arity. At any gap between consecutive exponents $u<v$ in the return write its equation as $A(\alpha)+\alpha^v E(\alpha)=0$, where the lower block $A$ has degree at most $u$ and the upper block $E$ has least exponent zero. Primitivity gives the nonzero algebraic integer $E(\alpha)$. Its magnitude is at most $j$ at each conjugate of modulus at most one. At each exterior conjugate $z$ the equation gives $|E(z)|\le j |z|^{u-v}$. Taking the nonzero integer norm gives

```math
                   (v-u)\ln M(P)\le (\deg P)\ln j .
```

Dobrowolski's bounded-term theorem supplies $\ln M(f)\ge\delta_k>0$. Since $\ln M(f)=m\ln M(P)$ and $m\le k-1$, we have $\ln M(P)\ge\delta_k/(k-1)$. Summing the gap bound over the $j-1$ gaps and using $\deg P\le N$ puts the entire return inside a window of size $O_k(Nj\ln(2j))$. When this window is shorter than $N+1$, it is harmless to enlarge it to that width. Thus the number of normalized returns of size $j$ at unrestricted span is at most

```math
                         [C_{k,r,A} j\ln(2j)]^{rj}.
```

In particular this is $\exp(O(j\ln j))$ uniformly over all symmetric five-term sources of the stated type. This estimate is weaker than a constant to the power $j$ but independent of the field and of the width. [Dobrowolski's bounded-term theorem, Theorem 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=1)

## The first random collisions in a family with shrinking house

For each prime $d\ge7$ consider

```math
                  P_d=X^{2d}-X^{d+1}-X^d-X^{d-1}+1.
```

These polynomials are irreducible. Indeed the trace polynomial $D_d(Y)-Y-1$ with $D_d(X+X^{-1})=X^d+X^{-d}$ reduces modulo $d$ to $Y^d-Y-1$, whose roots have Frobenius orbit of length $d$. The trace polynomial has a real root in $(-2,2)$, so $Y^2-4$ is not a square in its field; this establishes irreducibility of the reciprocal lift. Its positive real root has strictly largest modulus, and the number of exterior conjugates is $1+2\lfloor d/6\rfloor$. Every exterior root of modulus $R$ satisfies $R^{d-1}\le4$ by the defining equation. Thus the house tends to one. [Irreducibility and signature](../../solved-conjectures/research/lehmer-mahler-measure/small-reciprocal-measures-with-unbounded-pure-crossing-denominator.md) · [Strict largest modulus and power stability](../../solved-conjectures/research/lehmer-mahler-measure/long-power-trace-deficits-with-normalized-discriminant-above-one.md)

The shortest signed returns use five sites: a nonempty two-term subreturn forces torsion, and at reciprocal nontorsion roots, the elementary symmetric functions of a three-term or four-term zero sum and its reverse rule both out. For all sufficiently large $d$ there is just one five-site shape up to sign and translation. In fact a nonreciprocal five-term host or two distinct symmetric shapes would put a power of the root on a finite list of algebraic seeds. All powers of this positive root have degree $2d$, because the fiber over its unique largest-modulus power has size one and conjugacy gives equal fiber sizes. The finite-list alternative is therefore impossible. [Five-term classifications](reciprocal-roots-of-nonreciprocal-signed-pentanomials-come-from-finitely-many-lines.md)

Write $t=r/n$ for a uniform $r$-site mask and $Z$ for its number of occupied shortest supports. With $n>2d$ the number of candidate shortest supports is exactly $n-2d$ for all large $d$. The direction pair $d,1$ gives an anchored bound $(C\Delta)^{j-1}2$ for all $j$ with $\Delta=C'(1+n/d)^2$. At bounded $n/d$ this is a uniform exponential bound in $j$.

More generally assume $d\ge n^{9/10+\varepsilon}$ for a fixed $\varepsilon>0$, and $r\asymp n^{4/5}$. Then $t\Delta\le n^{-\eta}$ for some $\eta>0$ and all large $n$. A fixed-arity signed return has only $O_j(1)$ normalized templates, uniformly in the field and root, by the uniform nondegenerate unit-equation bound applied to powers of one nontorsion number. The expected sites in occupied primitive returns of sizes $6$ through a fixed $J$ are therefore $O_J(nt^6)$. For larger sizes sum $2nt\sum_{j>J}j(C\Delta t)^{j-1}$. Choosing $J$ sufficiently large in terms of $\eta$ gives $O(nt^6)$ again. Shortest overlaps account for another $O(nt^6)$ sites. Removing these sites leaves disjoint five-site supports each producing log loss $\ln(32/31)$. Thus if $K$ is the observed number of distinct binary sums on the mask, then

```math
             \mathbb E\big|\ln(2^r/K)-Z\ln(32/31)\big|=O(nt^6).
```

The shortest support count has a Poisson limit whenever $(n-2d)(r)_5/(n)_5$ converges, with parameter equal to that limit. For $n/d\to c>2$ and $r/n^{4/5}\to u>0$ the parameter is $(1-2/c)u^5$. These are unconditional native sampling laws for an increasing-degree family. They also apply on the common density-one prime set with $n=\lfloor\log_2p\rfloor$ whenever its sparse native factor is one of these $P_d$ in the indicated range. This prime implication makes no assertion about how often a moving $P_d$ occurs in a specified dyad. [Uniform sparse sieve, fixed-arity bound and Poisson argument](when-the-shortest-relations-account-for-all-collisions-in-a-sparse-prime-mask.md)
