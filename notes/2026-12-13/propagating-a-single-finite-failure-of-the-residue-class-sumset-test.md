# Propagating a single finite failure of the residue-class sumset test

Fix $k\ge2$. For each prime $p$ put $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$ and $m=\lfloor a/k\rfloor$. An eligible input has $a\ge k$ and $`\mathop{\mathrm{ord}}_p x\ge n`$. Write $B(x,m)=\Sigma_m(x^k)$ for the distinct subset sums of the first $m$ powers of $x^k$, including the empty sum.

The following two assertions are equivalent **at the same specified $k$**.

* At every eligible input $|\Sigma_{km}(x)|^4>|B(x,m)|^5$.
* On a set of primes of relative density one, all sufficiently large primes satisfy that inequality for all multipliers of odd squarefree order above $\sqrt p$.

In fact, in the second assertion one can check just the widths $a=km$ with $m$ having a prime divisor greater than $m/L(m)$, for any prescribed positive function $L(m)\to\infty$. One finite failure gives unbounded such widths. Even if it is an equality, a positive proportion of primes in suitable arbitrarily large dyadic intervals reproduce its exact ratio of logarithmic support sizes. A strict failure forces a number of distinct failing multipliers at one exact order proportional to $a$ on a positive proportion of primes in **every** sufficiently large dyadic interval when all widths are admitted. The first open value for the all-class test remains six. [Original fixed-$`k`$ criterion](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md)

## The residue-class product at a radical

Let $D$ be a subset of $\mathbb Z/k\mathbb Z$. For $v$ in a field, let $K_D(v,m)$ be the number of distinct subset sums on the indices $0\le i<km$ with $i\bmod k\in D$. Thus $`K_{\{c\}}(v,m)=|B(v,m)|`$ for every singleton, and the full residue mask gives $|\Sigma_{km}(v)|$. Consider also the product over all translates of the mask,
```math
          P_D(v,m)=\prod_{c\bmod k} K_{D+c}(v,m).
```
Let $\alpha$ be a nontorsion algebraic unit. Suppose $\beta^\ell=\alpha$ and $[\mathbb Q(\beta):\mathbb Q(\alpha)]=\ell$, with $(\ell,k)=1$. At the longer class width $M=\ell m$ there is an exact identity
```math
      K_{D+c}(\beta,\ell m)=
          \prod_{b=0}^{\ell-1}
               K_{\ell^{-1}(D+c-b)}(\alpha,m),\qquad
      P_D(\beta,\ell m)=P_{\ell^{-1}D}(\alpha,m)^\ell .                 \tag{1}
```
Indeed write each index as $i=b+\ell u$ with $0\le b<\ell$ and $0\le u<km$. Its contribution is $\beta^b\alpha^u$, with $u\bmod k$ in the residue mask on the right. The powers $1,\ldots,\beta^{\ell-1}$ are a basis over $\mathbb Q(\alpha)$, so choosing different subtotals in any lane gives a different whole sum. For every fixed $b$, the translated masks run through all translates of $\ell^{-1}D$ as $c$ varies. This proves both identities. In particular $|B(\beta,\ell m)|=|B(\alpha,m)|^\ell$ without a congruence assumption beyond coprimality.

If $\ell\equiv1\bmod k$, the operation raises $P_D$ to its $`\ell`$th power for every mask $D$ simultaneously. For the full mask the same holds for the unaveraged cardinality. For any $1\le r<k$ put $S_r(v,m)=|B(v,m)+v^rB(v,m)|$. In particular
```math
             P_{\{0,r\}}(v,m)
                  =S_r(v,m)^{k-r}S_{k-r}(v,m)^r.                         \tag{2}
```
There are $k-r$ translates in which the original two classes are still separated by $r$ as ordinary indices. The other $r$ have separation $k-r$. All intervals of first powers start at zero within their respective classes.

## From a finite witness to arbitrarily large primes

Suppose the original all-class test fails at $x_0$ with $m=m_0$. The full binary list must have a collision, since complete dissociation would give $2^{km_0}$ sums against $2^{m_0}$ in the denominator. The short-prefix transfer supplies a nontorsion unit $\alpha$ having the exact original binary partition through width $km_0$. The same is true starting from a failure of $P_D(x_0,m_0)^4>|B(x_0,m_0)|^{5k}$ whenever $|D|\ge2$. With all sums distinct, that comparison would have $|D|$ in place of $5/4$ in the ratio of the mean numerator log size to the denominator log size. [Signed transfer at every eligible prime](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

Write the unit class of $\alpha$ modulo torsion in $F=\mathbb Q(\alpha)$ as $u$ times a primitive lattice vector. For any positive integer $\ell$ coprime to $u$, every $`\ell`$th root $\beta$ has degree $\ell$ over $F$. The norm of $\beta^\ell=\alpha$ to $F$ gives $\ell\mid u[F(\beta):F]$, and the binomial equation gives the opposite degree bound. Thus $f_\alpha(T^\ell)$ is irreducible over the rationals. Here $f_\alpha$ is the monic minimal polynomial.

Choose any sufficiently large prime $\ell\equiv1\bmod k$ and prescribe $a'=km_0\ell$. For example put $X=2^{2^{a'}}$. Every prime $X<p\le2X$ has $n=2^{a'}+1$, $a=a'$ and $M=\lfloor a/k\rfloor=m_0\ell$. In each such interval a fixed positive proportion of primes have a scalar reduction $y$ of $\alpha$ of odd squarefree order $R>\sqrt p$. The proportion depends on the source. Removing primes $p\equiv1\bmod\ell$ costs a proportion $O(1/\ell)$ by Brun–Titchmarsh, since $\ell=O(a)$ here. Thus a positive proportion remains, uniformly at these unbounded choices of $\ell$. At each remaining prime let $z^\ell=y$ in the prime field. It is the unique root, and has the same order $R$. [High-order scalar reductions of a fixed unit](which-exact-order-contains-the-most-inverse-power-centers-from-one-line.md) · [Brun–Titchmarsh estimate](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

All binary partitions at $z$ through width $kM$ match those at the native root $\beta$. At a modular collision a signed word $Q(T)$ of degree less than $kM$ and coefficient one-norm at most $kM$ has resultant with $f_\alpha(T^\ell)$ divisible by $p$. If nonzero, its log absolute value is at most
```math
              \ell\deg(\alpha)\ln(kM)+kM\ln M(\alpha)<\ln p
```
for large $p$, uniformly for $\ell=O(a)$. Here $M(\alpha)$ denotes the Mahler measure, and $M(f_\alpha(T^\ell))=M(f_\alpha)$. Irreducibility now gives the native collision. Conversely, a native zero gives divisibility by the monic polynomial $f_\alpha(T^\ell)$, so it also vanishes modulo $p$ at $z$. [Exact transfer along varying inverse indices](a-five-fourths-sumset-test-on-a-squaring-cycle.md#linearly-many-failures-at-one-exact-order)

Consequently the numerator and denominator in the all-class comparison are respectively the $`\ell`$th powers of their original values. Formula (1) gives the same statement for $P_D$ and $|B|^{k}$ simultaneously for every $D$. Even exact equality persists. The class length $M=m_0\ell$ has a prime factor bigger than $M/L(M)$ once $L(M)>m_0$. A relative-density-zero exceptional set occupies a proportion tending to zero in every sequence of dyadic prime intervals, so it cannot remove these witnesses.

## What a strict failure forces at all large widths

Write $H_D(v,M)=4\ln P_D(v,M)-5k\ln|B(v,M)|$. Increasing $M$ by one adds $|D|$ sites to each translate and one to the denominator. Adding one binary site multiplies cardinality by a factor in $[1,2]$. Thus changing $M$ by one changes $H_D$ in absolute value by at most $k(4|D|+5)\ln2$. If $H_D(\alpha,m_0)=-\eta<0$, (1) yields $H_D(\beta,M)<0$ whenever
```math
            |M-\ell m_0|<\frac{\ell\eta}{k(4|D|+5)\ln2},
            \qquad \ell\equiv1\pmod k .
```
The full mask gives the same conclusion for the all-class inequality. In an arbitrary large dyadic prime interval there are at most two adjacent values of $a$. Choose an interval of indices $\ell$ centered around $M/m_0$ and of length a fixed positive fraction of $a$, so that the displayed strict inequality holds for either width. In each prime dyad, at least a fixed proportion $\delta>0$ have an odd squarefree high-order reduction of the native unit. For a positive proportion of such primes, a single reduction has $\gg_{\alpha,k,m_0}a$ distinct failing inverse powers of its own exact order.

To see this, fix a cutoff $J$ and let $h$ be the least common multiple of $ku$ and all primes at most $J$. Restrict to indices $\ell\equiv1\bmod h$ in the chosen interval, of which there are $N\asymp a/h$. All have full native radical degree. For each prime $p$ retain the indices coprime to $p-1$. A prime $q>J$ dividing $p-1$ can remove at most $N/q+1$ of the candidate indices if $q\nmid h$, and none if $q\mid h$. Only $q\le C a$ matter for a fixed $C$. The dyadic proportion of primes $p\equiv1\bmod q$ is $O(1/q)$ uniformly over this range by Brun–Titchmarsh. Thus the average number of removed indices over the entire prime dyad is
```math
      \ll N\sum_{q>J}\frac1{q^2}
            +\sum_{q\le C a}\frac1q \ll N/J+O(\ln a).
```
Choose $J$ large in terms of $\delta$ and then take $a$ large. By Markov's inequality, the proportion of primes losing at least half their candidates is less than $\delta/2$. On each remaining admissible prime all surviving indices give distinct inverse powers of a single source. A common preimage would have order dividing the difference of the two indices, yet that order is $R>\sqrt p$. The resultant bound still holds uniformly for every index in this interval, including composite indices. Each surviving inverse power therefore gives the claimed strict failure.

## A test using just two classes at a time

For $r=1$ one may replace the adjacent-pair question by the comparison $`P_{\{0,1\}}^4>|B|^{5k}`$. One tests $B+xB$ and $B+x^{k-1}B$ with the multiplicities in (2). The finite-to-asymptotic equivalence just proved applies for each fixed $k$. The **existence** of a working $k$ for this comparison is equivalent to the uniform positive selection fraction. More generally choose for each $k$ any mask $D$ whose pair differences generate $\mathbb Z/k\mathbb Z$ and which contains at least two positions.

Indeed a failure of the product gives at least one translate whose sumset size is at most $|B|^{5/4}$. Any pair of its classes has that same upper bound. Their sum map from $B^2$ cannot be injective. On the native lift its collision expresses the corresponding power $\alpha^{r-s}$ as a ratio of nonzero differences of elements of the native $B$. It belongs to $\mathbb Q(\alpha^k)$. This applies to every class difference. Bézout and the generating assumption give $\mathbb Q(\alpha)=\mathbb Q(\alpha^k)$. Ruzsa's triangle inequality for any of the pairs bounds $|B+B|\le |B|^{3/2}$. The ternary estimate therefore gives $M(\alpha)^k=M(\alpha^k)<16/3$. A uniform measure gap rules out failure for all sufficiently large fixed $k$. In the reverse direction a success for the product forces success for the full sumset because $P_D\le |\Sigma_{km}|^k$. The uniform-fraction consequence follows from the all-class criterion. [Two-class entropy bound and all-class converse](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#keeping-just-two-of-the-residue-classes)
