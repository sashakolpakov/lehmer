# How many high-order multipliers are sums of small-subgroup elements?

For each fixed integer $k\ge2$ and $\epsilon>0$, a set of primes of positive lower relative density has the following property. There is a multiplicative subgroup $H\subset\mathbb F_p^\times$ of order less than $p^{1/(k+1)}$ for which at least $p^{k/(k+1)-\epsilon}$ elements $x\in kH$ satisfy both

~~~math
   \operatorname{ord}_p(x)>p^{k/(k+1)-\epsilon},\qquad
   K_n(x)>D(p)=\frac{\sqrt p}{\sqrt{\log p}\,\log\log p},
   \qquad n=\lceil\log_2p\rceil .
~~~

Here $kH$ is the set of sums of $k$ subgroup elements, allowing repetitions, and $K_n(x)$ is the inverse probability that two independent fair binary sums on $1,x,\ldots,x^{n-1}$ agree. The number $Y_n(x)$ of distinct ordinary subset sums is at least $K_n(x)$. At each retained prime the bound holds for **every** nonzero element of $kH$ whose order is at least $n$. For $k=2$, differences $H-H$ also furnish the stated number of high-order multipliers. Taking $k$ sufficiently large, for every fixed $\epsilon>0$ this gives at least $p^{1-\epsilon}$ multipliers, all of order above $p^{1-\epsilon}$, at a positive lower proportion of primes.

We use the following specialization of the companion height result. For fixed $k$ and $b<1/(k+1)$, on a set of primes of relative density one, $K_n(x)>D(p)$ holds for all eligible nonzero signed sums of $k$ elements of a subgroup of order at most $p^b$. [Abelian height bound for small-subgroup sums](an-abelian-height-bound-for-sums-from-small-multiplicative-subgroups.md)

## Which sums survive reduction?

Fix $0<b<1/(k+1)$ and $0<\delta<1$ with $(k+1+\delta)b<1$. On a set of primes of relative density one, simultaneously for every $m\mid p-1$ with $m\le p^b$, the subgroup $H_m$ of order $m$ satisfies

~~~math
                 |kH_m|=\frac{m^k}{k!}+O_k(m^{k-\delta}).               \tag{1}
~~~

Moreover, for any prescribed signs, at most $m^{k-\delta}$ ordered $k$-tuples from $H_m$ participate in an equality of signed sums that fails at the associated complex roots of unity. The comparison is between two words with the same prescribed signs.

For a dyad $X<p\le2X$, put $M=(2X)^b$. Write an equality of two ordered signed sums as a vanishing sum of $2k$ terms, then divide by the last subgroup element. With a fixed choice of signs $s_1,\ldots,s_{2k}\in\{1,-1\}$ the normalized polynomials have the form

~~~math
   Q_{\boldsymbol i}(T)=s_{2k}+\sum_{h=1}^{2k-1}s_h T^{i_h},
                  \qquad 0\le i_h<m .
~~~

Call an exponent tuple an identity if $Q_{\boldsymbol i}$ vanishes at one, hence every, primitive complex $m$th root. Otherwise $R_{\boldsymbol i}=|\operatorname{Res}(\Phi_m,Q_{\boldsymbol i})|$ is a positive integer at most $(2k)^{\varphi(m)}$, by evaluation at the primitive roots. When $m\mid p-1$, the number of primitive $m$th roots in $\mathbb F_p$ solving $Q_{\boldsymbol i}(z)=0$ is at most $v_p(R_{\boldsymbol i})$. Indeed $\Phi_m$ splits into distinct linear factors modulo $p$. The number is the kernel dimension of multiplication by $Q_{\boldsymbol i}$ on $\mathbb F_p[T]/(\Phi_m)$, while the integral multiplication matrix has determinant of magnitude $R_{\boldsymbol i}$. The inequality follows from Smith normal form.

For one primitive generator $z$ of $H_m$, write $T_{m,p}$ for the number of nonidentity tuples with $Q_{\boldsymbol i}(z)=0$. Replacing $z$ by $z^u$ for $(u,m)=1$ permutes the tuples by multiplying all exponents by $u$ modulo $m$. It preserves the identity test by cyclotomic Galois symmetry. Adding the valuation bound over the nonidentity tuples gives

~~~math
  \varphi(m)\sum_{\substack{X<p\le2X\\m\mid p-1}}T_{m,p}\log p
          \le\sum_{\boldsymbol i\ {\rm nonidentity}}\log R_{\boldsymbol i}
          \le m^{2k-1}\varphi(m)\log(2k).                               \tag{2}
~~~

After cancellation, the number of primes having $T_{m,p}>m^{k-1-\delta}$ for any $m\le M$ is $O_k(M^{k+1+\delta}/\log X)$ by summing over $m$. There are only finitely many sign patterns for fixed $k$. This cost is $o(X/\log X)$ even when testing them all. Summing over dyads yields a single density-one prime set for this $k,b,\delta$.

Identify the complex $m$th roots with $H_m$ by sending a primitive generator to $z$. Each normalized tuple lifts back to exactly $m$ ordered pairs of words by restoring the common multiplier. At most $mT_{m,p}\le m^{k-\delta}$ pairs of words therefore give a new equality. Every word whose sum acquires a representation from a different complex class appears as the first word in at least one such pair. If $l$ complex classes merge into one finite-field class, at least $l-1$ such pairs occur. Thus the loss in the number of distinct signed sums is also at most $m^{k-\delta}$.

For ordinary sums, put $B_k=\prod_{q\le2k,\ q\ {\rm prime}}q$. Except for $O_k(m^{k-1})$ ordered complex $k$-tuples $(z_i)$, no ratio $z_i/z_j$ with $i\ne j$ has order dividing $B_k$: each fixed pair of positions has at most $B_k m^{k-1}$ exceptional tuples. For a tuple outside this set, consider any equality $\sum_i z_i=\sum_j w_j$ with $m$th roots. Partition its terms, with rational coefficients $\pm1$, into minimal vanishing subsums. By Mann's theorem, within each such subsum the ratio of any two roots has order dividing $B_k$. No subsum contains two of the $z_i$. Each of the $k$ subsums containing a $z_i$ requires at least one $w_j$, so each contains exactly one of each, and they must be equal. Thus this sum uniquely determines its multiset of summands. There are at least $(m^k-O_k(m^{k-1}))/k!$ distinct complex sums, and at most $\binom{m+k-1}{k}=m^k/k!+O_k(m^{k-1})$. The preceding loss estimate proves (1). [Mann, *On linear relations between roots of unity*](https://doi.org/10.1112/S0025579300005210)

For differences at $k=2$ the complex count is exact. A nonzero directed chord $d=u-v$ of the unit circle has at most two ordered endpoint pairs: the two intersections of $|u|=1$ and $|u-d|=1$ give $(u,v)$ and $(-v,-u)$, with one pair in the tangent case. For odd $m$ the second pair does not consist of $m$th roots, so the $m(m-1)$ ordered nonzero chords all differ. For even $m$ the involution $(u,v)\mapsto(-v,-u)$ preserves the pairs and has $m$ fixed nonzero chords, where $v=-u$. Its number of orbits is $(m(m-1)+m)/2=m^2/2$. Adding zero and using (2) gives

~~~math
 |H_m-H_m|=\begin{cases}
       1+m(m-1)+O(m^{2-\delta})&m\text{ odd},\\
       1+m^2/2+O(m^{2-\delta})&m\text{ even}.
       \end{cases}                                                      \tag{3}
~~~

## Enough high-order multipliers

It suffices to treat $0<\epsilon<1/6$. Put $a=1/(k+1)-\epsilon/(3k)$, $b=1/(k+1)-\epsilon/(6k)$ and fix $a<a'<b'<b$. Ford's Theorem 7, with shift $-1$, counts $\gg_{a',b'} X/\log X$ integers $p-1\le X$ with a divisor $m$ in $(X^{a'},X^{b'}]$. It counts the shifted primes themselves, each once regardless of how many suitable divisors it has. Discard the possible prime above $X$ and the primes below $X^{b'/b}$; together these cost $o(X/\log X)$. For the remaining primes,

~~~math
                           p^a<m\le p^b.
~~~

The two density-one conditions for $k,b$, one from (1) and one from the companion height result, remove another $o(X/\log X)$ primes. This argument for every sufficiently large $X$ proves positive lower relative density. Any $m$ in the stated range supplies $H=H_m$ with $|kH|\gg_k m^k\ge p^{k/(k+1)-\epsilon/3}$ up to a fixed factor. [Ford, Theorem 7](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n2-p01.pdf#page=12)

In a cyclic group of order $p-1$, the number of elements of order at most $V$ is $\sum_{r\mid p-1,\ r\le V}\varphi(r)\le V\tau(p-1)$, where $\tau$ is the divisor function. Take $V=p^{k/(k+1)-\epsilon}$. The elementary estimate $\tau(p-1)=p^{o(1)}$ shows that deleting zero and these low-order elements still leaves at least $p^{k/(k+1)-\epsilon}$ sums for every sufficiently large retained prime. Their orders exceed $n$, so the companion result applies at the original multipliers. Formula (3) gives the identical conclusion for differences when $k=2$. The lower density can depend on $k,\epsilon$.

For fixed $k$ the loss in the exponent has a sharp density interpretation. For any prescribed $\eta(p)\ge0$ tending to zero, primes for which **one** subgroup of size $m\le p^{1/(k+1)+\eta(p)}$ gives at least $p^{k/(k+1)-\eta(p)}$ distinct sums have relative density zero. Indeed $|kH_m|\le m^k$ would require $m\ge p^{1/(k+1)-\eta(p)/k}$. On $X<p\le2X$ these orders lie in a window $(y,z]$ with $y=X^{1/(k+1)-o(1)}$, $z=X^{1/(k+1)+o(1)}$; enlarge it at both ends by factors $e^{\sqrt{\log X}}$ to ensure $2y\le z$. Ford's Theorem 1(v) gives $H(2X,y,z)=o(X)$ because $\log(z/y)/\log y\to0$. Here $H(2X,y,z)$ counts integers at most $2X$ with a divisor in the window. His Theorem 6 bounds the number of shifted primes $p-1$ there by $O(H(2X,y,z)/\log X)$ since $y\le\sqrt{2X}$. This is $o(X/\log X)$, as required. [Ford, Theorems 1 and 6](https://annals.math.princeton.edu/2008/168-2/p01)

## A single large structured family on density-one primes

Fix $0<\epsilon<1/6$ and any prescribed function $J(p)\to\infty$. On a set of primes of relative density one there exist a prime $\ell\mid p-1$ and an integer $2\le k\le J(p)$ for which **one** sumset $kH_\ell$ contains at least $p^{1-\epsilon}$ elements of multiplicative order above $p^{1-\epsilon}$, each with $K_n(x)>D(p)$. In fact every eligible nonzero element of this sumset satisfies the same collision bound.

Set $\beta=\epsilon/12$ and temporarily fix $0<a<\beta/4$. For a prime drawn uniformly from $(X,2X]$, let $Z$ count its prime divisors of $p-1$ in $[X^{2a},X^{\beta/2}]$. Put $\mu_X=\sum_{X^{2a}\le\ell\le X^{\beta/2}}1/(\ell-1)$, summing over primes. Then

~~~math
  \mathbb E Z=\mu_X+o(1),\qquad
  \operatorname{Var}Z\le\mu_X+o(1),\qquad
  \mu_X\longrightarrow\log(\beta/(4a)).
~~~

For the first moment apply Bombieri–Vinogradov to the progression $1\bmod\ell$. For the second factorial moment the progressions are $1\bmod\ell\ell'$ with distinct primes in the interval. Each product occurs at most twice and is at most $X^\beta$, strictly below the distribution level. The total dyadic prime-counting errors divided by the number of primes are $o(1)$ in each application. Multiplicativity of $\varphi$ then gives $\mathbb E[Z(Z-1)]=\mu_X^2-\sum_\ell(\ell-1)^{-2}+o(1)$. The prime harmonic sum gives the limit for $\mu_X$. Thus the upper limiting dyadic fraction with $Z=0$ is at most $1/\log(\beta/(4a))$. [Bombieri–Vinogradov theorem](https://kskedlaya.org/ant/chap-bombieri.html)

If $Z>0$, take one of these prime divisors and put $\sigma=\log\ell/\log p$. Eventually $a\le\sigma\le\beta$. Take $k=\lfloor(1-\epsilon/3)/\sigma\rfloor$. Then $k\ge2$, $k\sigma>1-\epsilon/2$, and $(k+1)\sigma\le1-\epsilon/6$. For fixed $a,\epsilon$ there are only finitely many possible $k$, each eventually below $J(p)$. For each such $k$ apply (1) and the companion height bound at the fixed exponent $b_k=(1-\epsilon/6)/(k+1)$. Since $\ell\le p^{b_k}$, after deleting a common density-zero set the sumset has size $\gg_k\ell^k\ge p^{1-\epsilon/2}$ up to a fixed factor. Removing the at most $p^{1-\epsilon+o(1)}$ residues of order at most $p^{1-\epsilon}$ and zero gives the assertion.

For this fixed $a$ the exceptional upper dyadic fraction is at most $1/\log(\beta/(4a))$. Whether any qualifying family exists with $k\le J(p)$ is independent of the auxiliary cutoff $a$. Taking $a$ arbitrarily small therefore gives exceptional fraction tending to zero on dyads and hence relative natural density zero. This statement allows the number of summands to depend on the prime.
