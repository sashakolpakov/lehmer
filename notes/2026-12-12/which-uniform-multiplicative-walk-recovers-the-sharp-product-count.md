# Which uniform multiplicative walk recovers the sharp product count?

Let $A$ be a finite nonempty subset of an abelian group $G$ written multiplicatively. Write $P(A)$ for the largest number of ordered pairs of elements of $A$ at a single product. For a finite nonempty symmetric set $D$ of nonidentity directions, let $\rho_D$ be the largest eigenvalue of the walk which averages multiplication by $y\in D$ and kills the walk upon leaving $A$. Set $Q(A)=\sup_D |D|\rho_D^2$, with value zero when there are no eligible directions. This graph uses one step, and allows relations of every order among the directions.

For a nonempty $B\subset A$, let $E(B)$ count ordered quadruples with equal pair products. Put
```math
 U(A)=\max_{\varnothing\ne B\subset A} E(B)/|B|^2,
 \qquad L(A)=\max_{\|f\|_2=1,\, f\ge0,\,\mathop{\mathrm{supp}} f\subset A}
                    \|f*f\|_2^2 .
```
In every such group these quantities satisfy
```math
 \begin{aligned}
   U(A)&\le L(A)\le P(A),\qquad Q(A)\le L(A),
   \\ L(A)&\le 1+(1+2\log |A|)Q(A),
   \\ L(A)&\le (1+\log |A|)^2 U(A).
 \end{aligned}
```
In particular, the optimized uniform walk and the mean number of product representations on the best subset detect the same exponential growth on any scale much larger than $\log\log(3|A|)$. A single large product count can coexist with $L(A)\le3$, as shown below.

## Correlations of a single vector

For a nonnegative unit vector $f$ supported on $A$, put $a(y)=\sum_u f(u)f(uy)$. Thus $a(1)=1$ and $a(y)=a(1/y)$. Regrouping the multiplicative quadruples gives
```math
      \sum_y a(y)^2=\sum_t (f*f)(t)^2
          \le \sum_t r_A(t)(f^2*f^2)(t)\le P(A),
```
where $r_A(t)$ is the number of ordered pairs at $t$. For each $D$ the top eigenvalue has a nonnegative unit vector. Its Rayleigh quotient is the average of $a$ over $D$. Cauchy–Schwarz proves $|D|\rho_D^2\le L(A)$. In the other direction, write the positive nonidentity correlations of any $f$ in decreasing order as $a_1,\ldots,a_m$, with $m\le |A|^2$. For $D_j$ the symmetric threshold set of all directions with $a(y)\ge a_j$, excluding the identity, $Q(A)\ge |D_j|a_j^2\ge j a_j^2$. The harmonic sum over $j$ proves the upper bound for $L(A)$ in terms of $Q(A)$.

Allowing a finite symmetric step distribution $\mu$ including a possible atom at the identity gives an exact identity
```math
       L(A)=\sup_\mu\frac{\rho_\mu^2}{\sum_y\mu(y)^2}.
```
Indeed Cauchy–Schwarz gives the upper bound, and equality is obtained by choosing $\mu$ proportional to $a$ for a maximizing $f$. Here $\sum_y\mu(y)^2$ is the probability of returning to the identity in two unrestricted steps.

The normalized indicator of $B$ gives $U(A)\le L(A)$. Conversely the mapping $`f\mapsto\|f*f\|_2^{1/2}`$ satisfies the triangle inequality because Fourier orthogonality identifies it with the fourth norm of the Fourier transform on the compact dual of the finitely generated group of relevant elements. Write $s=|A|$ and $f_1\ge\cdots\ge f_s\ge f_{s+1}=0$. Splitting $f$ into nested indicators and using the triangle inequality yields
```math
   \|f*f\|_2^{1/2}
     \le U(A)^{1/4}\sum_{j=1}^s (f_j-f_{j+1})\sqrt j
     \le U(A)^{1/4}
            \left(\sum_{j=1}^s (\sqrt j-\sqrt{j-1})^2\right)^{1/2}.
```
The last sum is at most $1+\log s$, proving the claimed estimate. This is the elementary finite form of the passage from indicator estimates to a weighted fourth-moment estimate.

## A single exchange size gives the full coefficient at Salem radical sources

Fix a Salem number $1<\lambda<\sqrt2$ and any radical $\alpha^q=\lambda$, with $q$ positive and fixed. Put $H=\log M(\alpha)$. Write $A_n$ for the nonzero binary subset sums of the first $n$ powers. Then
```math
       \lim_{n\to\infty}\frac{\log n}{n}\log Q(A_n)
       =\lim_{n\to\infty}\frac{\log n}{n}\log U(A_n)
       =\lim_{n\to\infty}\frac{\log n}{n}\log L(A_n)
       =2(\log2)H .
```
The same conclusions hold in every sufficiently large degree-one prime reduction of this fixed source, with width $n=\lfloor\log_2 p\rfloor$. The upper bound follows from the fixed-unit upper estimate on $P(A_n)$ and the comparison above. The pair-product table transfers since $2H<\log2$. [Product bound and transfer](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#upper-estimate-and-exact-transfer)

For the lower bound fix $0<\eta<1$ and $0<\delta<1/4$. The full layer construction supplies $k$ distinct prime ideal generators $a_i$ and a scalar $g$ such that $B$ consists of the distinct elements $g\prod_{i\in S}a_i$ over all $s$-subsets of $k$ indices, with $B\subset A_n$, $s=\lfloor\delta k\rfloor$ and $s\sim\eta nH/\log n$. The underlying prime ideals are distinct, so all ratios with different signed exponent vectors are distinct. [Construction of the whole layer](which-entire-layers-of-a-multiplicative-cube-fit-inside-the-ordinary-salem-sums.md#normalizing-all-products-in-one-layer)

For independent uniform $s$-subsets $S,T$, let $j=|S\cap T|$; its expectation is $s^2/k$. Reassign the $2(s-j)$ singleton indices in their union to the two factors, keeping their individual sizes at $s$. Each product has at least $\binom{2(s-j)}{s-j}$ representations in $B^2$. Averaging, the central binomial bound and Jensen give
```math
              E(B)/|B|^2\ge \frac{4^{s(1-s/k)}}{2s+1}.
```
First take $n\to\infty$ at the fixed $\delta,\eta$, then $\delta\downarrow0$ and $\eta\uparrow 1$. This gives the asserted coefficient for $U,L$, and the comparison also gives it for $Q$.

An explicit walk already attains that limiting coefficient. Put $h=\lfloor s/2\rfloor$. For $D$ use all ratios of products of $h$ generators over disjoint numerator and denominator index sets. Then
```math
      |D|=\binom kh\binom{k-h}h,\qquad
      d_h=\binom sh\binom{k-s}h.
```
Each vertex of $B$ has $d_h$ neighbors inside $B$, obtained by moving precisely $h$ of its indices. The uniform vector on $B$ thus gives
```math
       |D|\rho_D^2\ge d_h^2/|D|
          \ge \binom sh^2\exp(-C s^2/k)
```
for an absolute $C$. Indeed the ratio of binomial factors left after $\binom sh^2$ is at least $((k-s-h+1)/k)^{2h}$, and $s/k\le1/4$. Using $\binom{s}{\lfloor s/2\rfloor}\ge2^s/(s+1)$ gives the same coefficient as $\delta\downarrow0$ and $\eta\uparrow1$. Every direction is a ratio of two endpoints of $B$, so comparing two directions at a reducing prime only compares two endpoint products. The transfer preserves the entire exchange graph on $B$.

## The full profile as the permitted prefix grows

Restrict the walk to directions $D\subset A_m/A_m$, where $A_m$ contains just the nonzero endpoints for the first $m$ powers, and denote the resulting supremum by $Q_{n,m}$. For the fixed radical sources above, in the native field and its degree-one reductions at natural width, every integer sequence $m=m(n)\to\infty$ with $m\le n$ satisfies
```math
   \log Q_{n,m}=(2+o(1))\frac{nH}{\log n}
       \mathcal H\!\left(\min(m/n,1/2)\right),\qquad
   \mathcal H(t)=-t\log t-(1-t)\log(1-t).
```
Thus a prefix of half the full length already attains the leading coefficient of the unrestricted optimized walk. For $m=o(n)$ with $m\to\infty$, the answer is asymptotic to $2mH\log(n/m)/\log n$. The proof uses the norm of each possible denominator and counts only divisors that can occur in that prefix.

For the upper bound, let $V=nH+O_K(\log n)$ and $W=mH+O_K(\log m)$ be increasing upper bounds for the log norms of endpoints of the two respective widths; the constants can be fixed for the source. In the native field write $R=A_m/A_m$. Since $R$ is symmetric, for any normalized nonnegative $f$ on $A_n$ one has
```math
    |D|\langle f,T_D f\rangle^2\le\sum_{z\in R}a(z)^2
       =\sum_{xv=yu,\,y/x\in R}f(x)f(v)f(y)f(u).
```
Fix a pair $(x,v)$. A permissible ratio $y/x$ has fractional ideal $I/J$ in lowest terms, with $I\mid(v)$ and $J\mid(x)$ by the integrality of $y$ and $u=vx/y$. Both ideals have norm at most $e^W$ because the ratio belongs to $R$. For each pair of ideals there are polynomially many candidates for $y$, uniformly in $x,v$. Its principal ideal is determined, all possible archimedean log moduli of endpoints are $O_K(n)$ in absolute value by integrality and the word bounds, and the unit lattice gives the polynomial count. The same estimates apply at the reducing primes. Indeed the endpoints, their pair products, and their equalities transfer. A comparison between a ratio from $R$ and a ratio of full endpoints also compares two endpoint products because $m\le n$.

Write $d(V,W)$ for the largest number of divisors of norm at most $e^W$ in any integral ideal of norm at most $e^V$. Each pair $(x,v)$ participates in at most $n^{O_K(1)}d(V,W)^2$ choices of $(y,u)$. Replacing $2f(x)f(v)f(y)f(u)$ by $f(x)^2f(v)^2+f(y)^2f(u)^2$ and using symmetry now shows
```math
                  Q_{n,m}\le n^{O_K(1)} d(V,W)^2 .
```
Separately $Q_{n,m}\le |A_m|^2\le\exp(2mH+O_K(\log m))$ by the endpoint box, packing and the elementary bound $\rho_D\le1$. These upper bounds apply at any fixed algebraic unit having $H>0$, with the modular assertion when $2H<\log2$.

If $W/V\to\theta>0$, put $T=V/(\log V)^3$. The factors of an ideal over prime ideals of norm at most $T$ have $\exp(o(V/\log V))$ possible divisors. There are $O_K(T)$ such prime ideals, and each exponent is $O(V)$. The other prime factors provide at most $\lfloor V/\log T\rfloor$ tokens counted with multiplicity, and a permitted divisor uses at most $\lfloor W/\log T\rfloor$ of them. Padding by unused tokens and applying the binomial sum bound gives
```math
        \log d(V,W)\le\big(\mathcal H(\min(\theta,1/2))+o(1)\big)
                          V/\log V .
```

If $W/\log V\to\infty$ and $W/V\to0$, take $u=\log(V/W)\to\infty$, $\sigma=u/\log V\in(0,1)$. For each ideal $I$ of norm at most $e^V$, weighting each divisor by its norm to the power $-\sigma$ gives
```math
       d_I(W)\le \exp(\sigma W)\prod_{\mathfrak p\mid I}
                       (1-(N\mathfrak p)^{-\sigma})^{-1}.
```
The log product is $o(\sigma W)$. Here are details for a varying $\sigma$. Prime ideals of norm above $V$ give $O(W/\log V)$ because there are at most $V/\log V$ in the ideal and $V^{-\sigma}=W/V\to0$. The prime ideal theorem, or its elementary Chebyshev upper bound for a fixed field, gives
```math
       \sum_{N\mathfrak p\le V}(N\mathfrak p)^{-\sigma}
          \ll_K \log\log V+ W/\log W .
```
Indeed partial summation bounds this by $`O_K(V^{1-\sigma}/\log V+1+\int_2^V t^{-\sigma}\,dt/\log t)`$. Substituting $z=(1-\sigma)\log t$ bounds the contribution below $z=1$ by $O(\log\log V)$ and that above one by $O(W/\log W)$. For $\sigma\ge1/4$ this already bounds the log of the factors over all primes up to $V$. For $\sigma<1/4$, first discard primes up to $\sqrt V$ at a log cost $O_K(\sqrt V\log\log V)$: every reciprocal local factor is $O(1+1/\sigma)$, $1/\sigma\le \log V$ eventually, and $W>V^{3/4}$. For the remaining primes the local negative log is $O((N\mathfrak p)^{-\sigma})$ because $u\to\infty$. All displayed errors are $o(\sigma W)$: in particular $1/(\sigma\log W)=1/u+1/\log W$, and $W/\log V\to\infty$ together with $u\to\infty$ gives $\log V=o(\sigma W)$ (split at $W=\sqrt V$). This proves the needed upper bound throughout this sublinear range.

For the lower bound first suppose $m/\log n\to\infty$. Fix $0<\eta<1$, $0<\delta<1/4$. Use the $s$-layer from the full-length construction, with $s\sim\eta nH/\log n$, $s/k\to\delta$, and prime norms in $[X,2X]$ for $X=C_Kk\log(2k)$. Use the exchange size
```math
                      h=\left\lfloor s\min(m/n,1/2)\right\rfloor .
```
All products of $h$ distinct generators also fit in the short prefix after multiplication by one common scalar. In detail, the balanced logarithms of each generator have bounded errors at the archimedean places, so for an $h$-fold product the errors relative to its common archimedean targets are $O_K(h)$. The full layer's construction needs only these errors to bound the end shifts and the shrinkage at the other conjugates; its $O_K(k)$ bound there can be replaced by $O_K(h)$ for this layer. The weighted log budget for the short common scalar is at least $mH-h\log(2X)-O_K(h+1)$. Here $h\log(2X)\le (\eta+o(1))mH$, $h=o(m)$, so that budget tends to infinity. This verifies all the same lattice-rounding and coefficient-window conditions at the short width. Thus every $h$-exchange is an eligible ratio in $A_m/A_m$.

For the uniform walk on those exchanges the preceding binomial calculation, retaining its dependence on $h$, gives
```math
       \log Q_{n,m}\ge 2\log\binom sh-C hs/k .
```
Indeed the factor after $\binom sh^2$ is at least $((k-s-h+1)/k)^{2h}$. If $m/n\to\theta>0$, Stirling's formula yields the coefficient $2\eta H\mathcal H(\min(\theta,1/2))-O(\eta H\delta)$ at scale $n/\log n$. Take $\delta\downarrow 0$ and $\eta\uparrow1$. If $m/n\to0$, then $h\sim\eta mH/\log n\to\infty$ and $s/h\sim n/m$. Using $\binom sh\ge(s/h)^h$ gives the lower estimate $(2\eta-o(1))mH\log(n/m)/\log n$.

Finally, on any subsequence where $m/\log n$ is bounded and $m\to\infty$, choose a fixed positive integer $J$ strictly above the limit superior of $mH/\log n$. Choose $k\asymp_K X/\log X$ balanced narrow principal prime generators of norms in $[X,2X]$, where $X=\exp((mH-D_0)/J)/2$ and $D_0$ is sufficiently large for the fixed source and $J$. The short common scalar for all $J$-subsets has a fixed sufficient budget, by the same calculation with log errors $O_K(J)$ and $J\log(2X)=mH-D_0$. On the long side use $s=\lfloor k/2\rfloor$, with ample budget since $k\log(2X)=o(nH)$ by the choice of $J$. Inside that layer, the $J$-exchange directions number $\asymp_J k^{2J}$ and the flat quotient tends to $4^{-J}$. Thus $\log Q_{n,m}\ge 2mH-O_{K,J}(\log m)$. The short cardinality bound gives the reverse leading estimate. Every growing prefix sequence has subsequences covered by these ranges, proving the full formula.

## A bound at every high-order mark

At every prime-field mark of order greater than $p^{1/3}$, for $n=\lfloor\log_2p\rfloor$ and every growing prefix $m\le n$, one has uniformly
```math
                         Q_{n,m}\ge m^{\log_2 3-o(1)} .
```
Use the free-stride theorem at width $w=m^{1-o(1)}$ to find a stride $h$ with $(w-1)h<m$ such that every binary word of width $w$ has a distinct evaluation at $x^h$. The field-size and order hypotheses hold uniformly because $p\ge2^m$ and the totient of the order grows faster than $m$. In the bound for the explicit stride one can take $w$ proportional to $m(\log\log m)^3/(\log m)^4$ with a sufficiently small fixed constant. [Free-stride theorem and scale](a-product-with-many-ordinary-binary-factorizations-at-every-high-order-mark.md#embedding-a-whole-family-into-the-ordinary-prime-field-word)

Put $L=\lfloor w/2\rfloor$, $t=\lfloor\log_2 L\rfloor$. In this free stride take the family $B$ obtained by evaluating
```math
               T^a\prod_{j\in S}(1+T^{2^j}),
               \qquad 0\le a\lt L,\quad S\subset\{0,\ldots,t-1\}.
```
The words are binary. Their lowest degree recovers $a$ and after removing this shift the digit projections recover $S$. Hence $|B|=L2^t$ and zero is absent. Ordered quadruples with the same pairwise shift sum and with the same pairwise inclusion count at every digit have equal pair products. The shift count is $(2L^3+L)/3$, and each digit supplies six choices. Thus
```math
                 \frac{E(B)}{|B|^2}
              \ge\frac{2L^2+1}{3L}\left(\frac32\right)^t .
```
Ordering the nonidentity correlations of the normalized indicator on $B$ now gives a uniform direction set with score at least $(E(B)/|B|^2-1)/(1+2\log|B|)$. Every such direction belongs to $B/B\subset A_m/A_m$ and the test vector is supported on $A_n$. This proves the bound. These particular collisions already hold for formal polynomial products.

## The highest fiber can escape every such walk in a prime field

For every sufficiently large prime $p$ there is a set $A\subset\mathbb F_p^\times$ with $|A|\asymp\sqrt p$, $P(A)=|A|$, and $L(A)\le3$. The same construction permits smaller cardinalities by retaining a subset of the indices. Work first in the additive exponent group of order $N=p-1$. Choose an odd prime $q\asymp\sqrt N$ sufficiently small that $2q^2+q<N/50$, by Bertrand's postulate. Use the Erdős–Turán construction. [Cilleruelo and Lê, Lemma 3](https://matematicas.uam.es/~franciscojavier.cilleruelo/Papers/On%20a%20question%20of%20Sarkozy%20-%20revision%204.pdf#page=6)

The integers
```math
                  b_i=2qi+(i^2\bmod q),\qquad 0\le i\lt q
```
have distinct ordered nonzero differences. Indeed equality of two differences forces the same index difference by reduction to the nearest multiple of $2q$, since the remainder difference lies in $[-q+1,q-1]$. Reducing the equality modulo $q$ then gives the same index sum modulo $q$ after canceling the nonzero index difference. As $q$ is odd both ordered indices are thereby determined. This also implies uniqueness of unordered pair sums, including repeated indices.

Translate the $b_i$ by $\lceil N/10\rceil$ to obtain $B\subset[N/10,N/8]$ for all sufficiently large $N$. In the exponent group let $A'=B\cup(-B)$. The residues in $B+B$, $-(B+B)$, and $B-B$ occupy disjoint bands. Every nonzero sum has at most two ordered representations in $A'$. The zero sum has exactly $2q$ ordered representations. Exponentiating $A'$ with a generator of $\mathbb F_p^\times$ gives $A$. For every nonnegative unit vector on $A$, Cauchy–Schwarz gives $`(f*f)(1)\le1`$. The nonidentity products contribute at most $`2\sum_{t\ne1}(f^2*f^2)(t)\le2`$ to the squared convolution norm. Thus $Q(A)\le L(A)\le3$ even at this maximal single fiber. The sets in this construction are arbitrary subsets of the multiplicative group. The binary subset-sum structure would have to supply additional information to infer a large graph value.

At a mark of multiplicative order above $p^{1/3}$ with $x\in\mathbb F_p^\times$ and the natural width $n$, it is sufficient for the full gap to prove that either the ordinary subset sums number at least $e^{an}$ or there exists a symmetric nonidentity direction set $D$ satisfying $|D|\rho_D^2\ge\exp(bn/\log n)$, for absolute $a,b>0$. The first alternative follows from the all-prime support criterion under Lehmer, so this is an equivalent formulation. One can replace the graph alternative by $U(A_n)\ge\exp(bn/\log n)$ or by the corresponding $L(A_n)$ bound, adjusting $b$ if needed. The fixed-source coefficient in this note still depends on $H$. [Finite gap criterion](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)
