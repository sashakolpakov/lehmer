# Pointwise mixing in every ideal quotient at a moving algebraic unit

Fix $H_0>0$. Let $\alpha$ be a nontorsion algebraic unit of degree $d\le\ln n$, with $0<H=\ln M(\alpha)\le H_0$, and put $O=\mathbb Z[\alpha]$. For an ideal $I$ of index $Q\ge2$ in $O$, let $\mu_n$ be the law modulo $I$ of the ordinary word $\sum_{j<n}B_j\alpha^j$ with independent fair bits. There are $c_{H_0}>0$ and $n_0(H_0)$ such that for every $n\ge n_0(H_0)$ and **every** such ideal,
```math
 \ln Q\le \frac{c_{H_0}nH}{d\ln(d+2)\ln n}
 \quad\Longrightarrow\quad
     \sum_{\chi\ne1}|\widehat\mu_n(\chi)|\le n^{-2},
 \qquad \max_{a\in O/I}|Q\mu_n(a)-1|\le n^{-2}.                       \tag{1}
```
This permits a varying field, unit and ideal, including ideals at ramified primes and in nonmaximal orders. One intersection ideal gives the same conclusion for simultaneous readings. For instance all $k$ levels modulo $(\alpha-b)^k$, $b=\pm2$, have pointwise near-uniform mass jointly whenever $k\ln|P(b)|$ satisfies (1), where $P$ is the monic minimal polynomial. At a prime marking whose original binary partition lifts exactly, every such observation is a function of that same ordinary endpoint. These statements still allow $H\to0$. [Exact partition at a selected multiplier](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md) · [Fixed-source mixing in simultaneous ideals](../2026-12-09/when-one-binary-word-mixes-in-all-simultaneous-ideal-quotients.md)

## An annihilating polynomial with small circle norm

There is an integral multiple $F$ of $P$ with nonzero end coefficients, degree at most $W=C_{H_0}d\ln(d+2)$, coefficient magnitudes bounded in terms of $H_0$, and
```math
                         \sup_{|z|=1}|F(z)|\le C_{H_0}\sqrt W .         \tag{2}
```
Take an integer $W$ of the indicated order and an integer digit alphabet of fixed size $J$ with $\ln J>H_0+2$. Native evaluations of $W$ such digits have at most $(C_J W)^d\exp((W-1)H)$ values. Subdivide the real and complex embedding boxes into cells of side $1/4$; a nonzero difference of algebraic integers has nonzero integral norm, so no cell holds two endpoints.

For uniform independent digits, subtract their common mean at each position. At every one of $C W$ equally spaced points on the unit circle, quantize the real and imaginary evaluations to their nearest multiple of $K\sqrt W$. Each integer bin index $Z$ has $\Pr(|Z|\ge j)\le 2\exp[-c_J K^2(j-1/2)^2]$ for $j\ge1$ by Hoeffding's inequality. Its entropy is $O_J(e^{-c'_J K^2})$: for $t=c_J K^2/8$ use $\mathcal H(Z)\le t\mathbb E|Z|+\ln\sum_{l\in\mathbb Z}e^{-t|l|}$. Take an absolute mesh constant $C$ large and then $K$ sufficiently large in terms of $J$. Subadditivity gives joint bin entropy below $W/2$. Some bin vector therefore contains at least $\exp[W(\ln J-1/2)]$ original words. Increasing $C_{H_0}$ in the choice of $W$ makes this exceed the number of native endpoints. Two distinct words in the same bin vector have the same endpoint. Their difference is divisible by $P$, with magnitude $O_J(\sqrt W)$ at all sample points. For any polynomial $U$ of degree below $W$, Cauchy's formula on disks of radius $1/W$ gives $\sup_{|z|=1}|U'(z)|\le eW\sup_{|z|=1}|U(z)|$, using the maximum principle on the reversed polynomial outside the disk. Our mesh therefore bounds the full supremum by twice the sampled supremum. Remove any initial monomial to obtain (2). The auxiliary alphabet selects a recurrence; the walk in (1) uses ordinary fair bits only.

We also need the weaker bound $`A=\|P\|_1\le\exp[O_{H_0}(\sqrt{d+1}\ln(d+2))]`$. Here is a direct determinant proof. Attach $m=\lceil\sqrt d\rceil$ normalized derivative rows, of orders $0,\ldots,m-1$ at a point $|z|=1$, to the power rows at the $d$ distinct conjugates; there are $N=d+m$ columns. The absolute confluent Vandermonde determinant equals $`|\mathop{\mathrm{disc}}P|^{1/2}|P(z)|^m`$. The conjugate rows have norm at most $\sqrt N\max(1,|\sigma\alpha|)^{N-1}$, and the $`i`$th normalized derivative row has norm at most $`\sqrt N\,N^i`$. Hadamard's inequality and the nonzero integral discriminant give the asserted log bound on $\sup |P|$. Parseval and Cauchy–Schwarz cost at most a further factor $\sqrt{d+1}$ for $A$. In the degree range of (1) both $A$ and all fixed powers of $A$ are $n^{o(1)}$, uniformly.

## What agreement of the short carries determines

Let $q$ be the least common multiple of the orders of the cyclotomic roots of $F$, taking $q=1$ for an empty list. Then $\ln q=O(W^{2/3}\ln(W+2))=o(\ln n)$ uniformly. Indeed any order $v$ in the list has $\varphi(v)\ge\sqrt{v/2}$ and $v\le2W^2$. The orders up to $W^{2/3}$ have total log at most $O(W^{2/3}\ln(W+2))$. Each larger distinct order consumes at least $c W^{1/3}$ of the degree. Hence $q=n^{o(1)}$.

Take a block of $L$ consecutive sites starting at zero. For a character write $v_i\in[-1/2,1/2)$ for its real phase at $\alpha^i$, and record the integers $F(T)v_i$, where $T$ denotes forward shift and the entire recurrence fits inside the block. Define a subgroup of characters of $O/I$ by
```math
                 B=\{\chi:(\alpha^q-1)\chi=0\}.
```
We claim that the record identifies the coset modulo $B$ provided
```math
 L\ge n^{1/3},\qquad
 L\ge q+2d+2+
   \frac{\ln Q+(d-1)\ln B_P+d\ln2+1}{H},\qquad
 B_P=\prod_\sigma(1+|\sigma\alpha|)\le 2^d e^H.                        \tag{3}
```

Suppose two records agree and write $w_i$ for their phase differences. The common relation $F(T)w=0$ extends the $L$ real readings to a two-sided recurrence since the two end coefficients are nonzero. The sequence $z=P(T)w$ satisfies $C(T)z=0$, $C=F/P$. Its first $L-d$ readings are integers of magnitude at most $A$. If $C$ is constant then $z=0$. Otherwise it extends rationally by $C$ since there are enough initial integer readings. For nonzero $z$, let $R$ be its primitive integral minimal recurrence, of degree $a\le W$, with positive leading coefficient $a_0$ and nonzero constant. It divides $C$ over the rationals.

Here are the details excluding noncyclotomic factors of $R$ even when it is nonmonic. On $V=\mathbb Q[X]/(R)$ let $\ell(X^j)=z_j$. The pairing $\ell(vv')$ is nondegenerate by minimality. Write $E_i=\sum_{0\le j<i}\mathbb Z X^j$ inside $V$. For $i\ge a$ one has $[E_{i+1}:E_i]=a_0$, since every leading coefficient of an integral multiple of the primitive $R$ is divisible by $a_0$ and a shift of $R$ attains it. Put $b=L-d-2a+1$. For all large $n$ this is positive under (3). The Hankel matrix $D_0=(z_{i+j})_{0\le i,j<a}$ is nonsingular. Enlarge its row lattice from $E_a$ to $E_{a+b}$ with the columns left fixed. The pairings are still integral from the given block, hence $|\det D_0|\ge a_0^b$. The shifted matrix $D_b=(z_{b+i+j})$ equals $D_0$ times multiplication by $X^b$ in the power basis. Jensen's formula applied to $\det(D_0+\zeta D_b)$ around the circle, and the entry bound $2A$ there, give
```math
                      b\ln M(R)\le a\ln(2\sqrt a\,A).
```
If $R$ has a noncyclotomic factor, either $\ln M(R)\ge\ln2$ from a nonunit integral factor or an irreducible noncyclotomic unit factor gives $\ln M(R)\ge(\ln2)/(4W)$ by Dimitrov. The case of a nonmonic leading coefficient also gives the first alternative. Both contradict $b\ge n^{1/3}-O(W)$ at large $n$. [Dimitrov's bound](https://arxiv.org/abs/1912.12545) · [Finite Hankel and denominator argument](how-a-short-circular-interval-forces-an-integral-unit-recurrence.md#an-annihilating-polynomial-without-a-coefficient-bound)

Thus $R$ has only cyclotomic factors. On each residue class modulo $q$, $z$ is a polynomial in the progression variable of degree at most $W-1$, by the usual solution of a constant-coefficient recurrence, including repeated roots. On the integer block each such polynomial assumes at most $2A+1$ integer values. A nonconstant one can do this on at most $W(2A+1)$ positions. Since $q W(2A+1)=n^{o(1)}$, (3) forces all these polynomials to be constant. Therefore $z$ is $q$-periodic.

On the common interval $w_{i+q}-w_i$ is now a real $P$-recurrence bounded by two. It represents the phases of $(\alpha^q-1)(\chi-\chi')$. The first $d$ readings lift to $`\mathop{\mathrm{Tr}}(y\alpha^i)`$ for a field element $y$ by the trace pairing and rationality, and the recurrence propagates this lift. If $y\ne0$, set $z'=P'(\alpha)y$. The character condition gives $z'I\subset O$, hence $|N(z')|\ge1/Q$. Vandermonde inversion at the first and last $d$ readings of this interval gives $|N(z')|\le 2^d B_P^{d-1}e^{-(L-q-d)H}$, contrary to (3). This is the trace-dual estimate for all ideals, with the extra $2^d$ for the doubled phase bound. Thus the compared characters differ by an element of $B$, as claimed. [Trace-dual norm and carry injection](../2026-12-09/when-one-binary-word-mixes-in-all-simultaneous-ideal-quotients.md#the-recurrence-carries-identify-a-character)

## Counting cosets and smoothing their multiplicity

Fix $L$ as the ceiling of the maximum on the right of (3). For a coset $D$ of $B$ put $a_L(D)=\max_{\chi\in D}|\widehat\mu_L(\chi)|$. The record of a nontrivial coset is nonzero because the zero character has zero record. For the character attaining the maximum, convolution on coefficient vectors and Parseval give
```math
 \sum_i |F(T)v_i|^2\le \sup_{|z|=1}|F(z)|^2\sum_{j\lt L}|v_j|^2 .
```
Extend the readings by zero for this norm bound and retain only the full recurrence rows. Also $\prod_{j<L}|\cos(\pi v_j)|\le\exp(-c\sum_j |v_j|^2)$. Distinct cosets have disjoint sets of integer records. Summing over all possible records, with $\vartheta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}$, gives for any positive integer $h$
```math
   \sum_{D\ne B}a_L(D)^h
      \le \vartheta(c_{H_0}h/W)^L-1 .
```
Multiplication by $\alpha^L$ permutes these cosets. Hölder over $h$ disjoint blocks gives the same upper bound for $\sum_{D\ne B}a_{hL}(D)$, using the products of the successive coset maxima. Independent extra bits preserve the bound. For $h\ge C_{H_0}W\ln n$ and $L\le n$ the right side is at most $n^{-4}$.

There is enough time to smooth the subgroup $B$ itself: it is dual to the quotient by $I+(\alpha^q-1)O$, whose index $Q_B$ is at most $2^d e^{qH}$. Use the fixed-source carry estimate with this index, the explicit coefficient norm $A$ above, block length $L_0=d+1+\lfloor(\ln Q_B+(d-1)\ln B_P)/H\rfloor$, mark count factor $(2\lfloor A/2\rfloor+1)^{d+1}$ and one-coordinate contraction $\cos(\pi/(2A))$. Its proof gives $\sum_{\eta\in B,\eta\ne1}|\widehat\mu_t(\eta)|\le n^{-4}$ once
```math
       t\ge C L_0 A^2\big[(d+1)\ln(A+1)+\ln n\big].
```
This right side is $n^{o(1)}$, since $q,A=n^{o(1)}$ and $1/H\ll d$. For $Q_B=1$ the assertion is immediate. In particular $t=\lfloor n/3\rfloor$ works. Importantly this smoothing cost is paid only on the small quotient.

For any coset $\chi+B$, orthogonality on $B$ gives
```math
 \sum_{\eta\in B}|\widehat\mu_t(\chi+\eta)|^2
       \le \sum_{\eta\in B}|\widehat\mu_t(\eta)|^2\le1+n^{-4}.
```
Indeed the sum on the left is the sum over $X_t-X_t'$ annihilated by $B$, with each weight multiplied by the phase of $\chi$. Its absolute value can only increase on removing those phases. Apply Cauchy–Schwarz to the two initial segments of length $t$ of the full word, since multiplication by $\alpha^t$ permutes $B$. Their product of Fourier amplitudes sums to at most $1+n^{-4}$ on every coset. On the remaining segment $n-2t$, the coset-supremum bound just proved applies with $h=\lfloor(n-2t)/L\rfloor$. Under (1), taking $c_{H_0}$ small ensures $h\ge C_{H_0}W\ln n$ because the other terms in $L$ are $O(n^{1/3}+(d^2+1)/H+q)=o(n/(W\ln n))$. Summing over nonzero cosets costs at most $(1+n^{-4})n^{-4}$. The nontrivial characters in $B$ contribute at most $n^{-4}$ from their initial segment alone. Fourier inversion gives (1).
