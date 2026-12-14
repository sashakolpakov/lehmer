# How many higher binary digits occur in a single signed return?

Let $R=\mathbb Z[\alpha]$ for an algebraic unit of degree $d$. Write $Y$ for the number of distinct binary sums of the first $n$ powers of $\alpha$. For $j\ge1$ define the following subset of $R/2R$:
```math
  D_j=\left\{2^{-j}G(\alpha)\bmod 2R:
         G\in\{-1,0,1\}[T],\ \deg G\lt n,\ G(\alpha)\in 2^jR\right\}.
```
Here $`G\in\{-1,0,1\}[T]`$ means its coefficients belong to that alphabet, and the zero word is included. Every residue in $D_j$ comes from one signed word on the original positions. For $t\ge2$ put
```math
   \gamma_t=-2^{1-t}\log_2(1-2^{1-t}).
```
If $D_j$ spans a proper subspace over $\mathbb F_2$ for even one $1\le j<t$, then
```math
               \frac{\log_2 Y}{n}\ge \frac{\gamma_t}{2(2^t-1)+\gamma_t} .
               \tag{1}
```
For example, absence of a single linear direction at the third digit, $j=2$, gives rate at least $\log_2(4/3)/(56+\log_2(4/3))$. This also applies at eligible short prime lists with a signed collision, using their common marked lift. The relation-preserving lift identifies the full binary endpoint count with $Y$, and an exponential count retains a fixed positive fraction of the original positions by the shattering bound. [Exact transfer to the original prime](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix) · [From endpoint counts to dissociated positions](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

There is also a count of individual residues. Along any sequence with $\rho=(\log_2Y)/n\to0$, one reference word $x$ in a largest fiber gives, simultaneously at every $1\le j<t$, at least $2^{(1-o(1))d}$ distinct residues in $D_j$. Each comes from a difference $y-x$, so the allowed sign at each site is the same for all these witnesses. Every nonzero digit counted has a native representative with $2^{j+1}-1$ disjoint signed representations. The resulting arithmetic progressions in the binary sumset all pass through the reference sum. The depth $t$ can grow subject to $8^t\rho\to0$ and $d\to\infty$. A finite bound below also covers small degrees.

## Two bases already span the raw first digit

At width $n\ge2d$ the raw set $D_1$ always spans $R/2R$. Suppose a nonzero linear functional $\lambda$ annihilates it. Since $R$ is free over the integers, lift $\lambda$ to an additive map $\widetilde\lambda:R\to\mathbb Z/4\mathbb Z$ reducing to $\lambda$ modulo two. Whenever two binary endpoints $a,b$ are congruent modulo $2R$, their difference is a single signed word and $(a-b)/2\bmod 2R\in D_1$. Hence $\widetilde\lambda(a)=\widetilde\lambda(b)$. Its value on binary endpoints is therefore a function $h$ of their residue modulo two.

The first two disjoint blocks of $d$ consecutive powers are each a basis modulo two. For a residue $y$, let $f(y)$ and $g(y)$ be the values of $\widetilde\lambda$ on its binary representative in the first and second basis respectively. These representatives use disjoint sites, so
```math
                    f(y)+g(z)=h(y+z)\quad (y,z\in R/2R).
```
The two basis representatives of zero are empty, so $f(0)=g(0)=0$ and setting one variable to zero gives $f=g=h$. Thus $h$ is additive and has image in $`\{0,2\}\subset\mathbb Z/4\mathbb Z`$. Its reduction modulo two is $\lambda$, a contradiction. If $D_1$ fails to span, then $n<2d$ and $Y\ge2^{\min(n,d)}>2^{n/2}$ by the first independent positions. This argument gives the raw span. The disjoint representations and progressions through a single reference sum below require additional equalities among the binary endpoints.

## A cube missing its last vertex

The argument works first for any list $a_1,\ldots,a_n$ in a free abelian group $R$ of rank $d$. Put $F(x)=\sum_i x_i a_i$ for binary words, and write $\oplus$ for addition of words modulo two. Fix a nonempty fiber $A$ of the exact sum, with $|A|=2^{n-r}$. There is a reference $x\in A$ such that independent uniform binary directions $u_1,\ldots,u_t$ satisfy
```math
       x\oplus\bigoplus_{j\in S}u_j\in A
            \quad\text{for every }S\subsetneq[t]                       \tag{2}
```
with probability at least $2^{-(2^t-1)r}$. Indeed the density of full cubes when $x$ is uniform on all words is at least $2^{-2^t r}$. More generally for nonnegative $f$ the average of its product over full cube vertices is at least $(\mathbb E f)^{2^t}$. Induct by fixing the last direction $h$, applying the previous bound to $f(z)f(z\oplus h)$, then Jensen's inequality in $h$. Since (2) requires $x\in A$, averaging over $A$ proves the claim. For the same $x$ and every $2\le s\le t$, the probability of (2) with $s$ directions is at least the same lower bound, by projecting onto the first $s$ directions.

On this event the far corner $y=x\oplus u_1\oplus\cdots\oplus u_s$ obeys
```math
    F(y)-F(x)=(-2)^{s-1}
               \sum_{i=1}^n(-1)^{x_i}a_i\prod_{j=1}^s u_{j,i}.       \tag{3}
```
Take the alternating sum of $F$ on all vertices. All proper vertices give the same value. For one coefficient the mixed difference of the bit parity function is $(-2)^{s-1}$ times the product of the $s$ input bits, with the sign reversed if the initial bit is one. This proves (3), including when cube vertices coincide. In particular the new digit is read from the intersection of $s$ actual returning masks: each one-direction corner has the reference sum. The remaining proper vertices impose the higher overlap equalities needed for divisibility.

## Disjoint representations of one nonzero value

In fact each normalized value $c=(F(y)-F(x))/2^{s-1}$ has $2^s-1$ **disjoint** signed representations. For $v\in\mathbb F_2^s$ let $z_v$ be the sum of $(-1)^{x_i}a_i$ over the sites with row $(u_{1,i},\ldots,u_{s,i})=v$. For $S\in\mathbb F_2^s$ put $L_S=\sum_{v:S\cdot v=1}z_v$, the corner value minus the reference. All $L_S$ vanish except possibly $L_{\boldsymbol{1}}=F(y)-F(x)$. The Walsh transform of $(z_v)_v$ at $S$ is $\sum_vz_v-2L_S$. Inverting it in $R\otimes\mathbb Q$ gives
```math
                z_v=(-1)^{1+|v|}c\qquad(v\ne0).                       \tag{6}
```
When $c\ne0$ all these blocks are nonempty. There are $2^{s-1}$ odd rows representing $c$ and $2^{s-1}-1$ nonzero even rows representing $-c$, with the same reference signs throughout. By switching any choice of whole blocks in the binary word $x$, the attained sums contain
```math
   F(x)+k c\qquad (1-2^{s-1}\le k\le 2^{s-1}).
```
All these progressions have the same center $F(x)$ as $c$ varies. Choose one $c$ per nonzero digit class obtained. Their noncentral points are pairwise distinct: if $k c=k'c'$ in the free abelian group with both scalars nonzero, first compare their valuations at two, then divide by the common power of two and reduce modulo two. This gives $c\equiv c'\pmod{2R}$. Torsion freeness separates the multiples along each individual progression. Consequently if $N_s$ is the number of distinct digits obtained from the fixed reference, then
```math
                         Y\ge 1+(2^s-1)(N_s-1).                        \tag{7}
```
More strongly, in (1) one may replace $D_j$ by just those residues of native targets $c$ admitting $2^{j+1}-1$ nonempty pairwise disjoint signed representations, together with zero. Indeed the spanning argument below uses only targets from (6) and their translates in the exponent interval. Every such target also gives one signed word with value $2^j c$ by combining $2^j$ of its disjoint representations.

## The bias of one digit on the allowed cubes

Write $B_i=a_i\bmod 2R$. A linear functional $\lambda$ on $R/2R$ has weight $`w(\lambda)=|\{i:\lambda(B_i)=1\}|`$. Conditional on (2) for $s$ directions and the chosen $x$, denote by $\mu_s$ the law of $(F(y)-F(x))/2^{s-1}\bmod 2R$. For every $\lambda$ its Walsh coefficient satisfies
```math
       |\widehat\mu_s(\lambda)|
            \le 2^{(2^t-1)r-\gamma_s w(\lambda)} .                    \tag{4}
```

To see this, assign each factor in the indicator of (2) to a direction absent from its index set. The indicator is a product of $s$ functions $g_j$ of absolute value at most one, with $g_j$ independent of $u_j$. The Walsh sign from (3) equals $(-1)^{\sum_{i\in W}\prod_j u_{j,i}}$, where $W$ is the support of the functional. Apply Cauchy–Schwarz $s-1$ times to the expectation of that sign times $\prod_jg_j$. At step $j$, take the outer expectation over all variables except $u_j$, drop the bounded factors from $g_j$, and square the inner expectation by introducing two independent copies of $u_j$. The surviving copies of $g_s$ are independent of $u_s$. In the accumulated sign, the coefficient of $u_{s,i}$ is the product of the $s-1$ bit differences between the two copies of each earlier direction for $i\in W$. Averaging over $u_s$ gives zero unless every such product vanishes. These products are independent across $i$ and are one with probability $2^{1-s}$. The $2^{s-1}$-st power of the absolute expectation is at most $(1-2^{1-s})^{w(\lambda)}$. Dividing by the probability of (2) proves (4).

## How many directions one word can attain

Suppose the columns $B_i$ include $L\ge1$ disjoint bases. For $0<u\le1/2$ let $h_2(u)$ be binary entropy in bits. For each $2\le s\le t$ we have
```math
  \sum_z\mu_s(z)^2\le
      2^{-d(1-h_2(u))}
             +2^{2(2^t-1)r-2\gamma_t uLd}.                          \tag{5}
```
The reciprocal of the right side is a lower bound on the number of individual digit residues attained. For a uniform $\lambda$ write $w_b$ for its weight on basis $b$, which has distribution $\mathrm{Bin}(d,1/2)$. The bases give $w\ge\sum_b w_b$. For $0<z\le1$, Hölder bounds $\mathbb E z^{w/L}$ by $\prod_b(\mathbb E z^{w_b})^{1/L}=((1+z)/2)^d$. Setting $z=u/(1-u)$ shows that at most $2^{dh_2(u)}$ functionals have $w\le uLd$. Use bias at most one on those and (4) on the rest. Parseval gives (5), since $\gamma_s\ge\gamma_t$ for $s\le t$.

For consecutive powers take a largest fiber, so $r\le\log_2Y$. Each block of $d$ consecutive powers is a basis modulo two, as multiplication by a unit is invertible. For $n\ge d$ take $L=\lfloor n/d\rfloor$. Also $d\le\log_2Y$ by the first basis, and $Ld>n-d$. Under $8^t\rho\to0$, take
```math
             u=\frac{(2^t-1)r+d}{\gamma_t Ld}=o(1).
```
Here $\gamma_t\ge 4^{1-t}/\ln 2$. The second term of (5) is $2^{-2d}$, proving the growing-depth count when $d\to\infty$. For bounded $d$, one can increase the numerator's $d$ term to $\sqrt{\gamma_tLd}$, which still gives $u=o(1)$ and now makes the second term tend to zero. The lower bound on the number of residues tends to $2^d$ along each fixed degree, giving all residues eventually. The case $n<d$ has $Y=2^n$.

## Why a missing direction gives a positive rate

For (1), take $n\ge d$ and put $m=n-d+1$. Apply (2) on the first $m$ positions, using a largest fiber there. Its deficit $r$ is at most the full $\log_2Y$. Fix a level $s-1$ and let $V$ be the span of the residues attained via (3). Let $U$ be the smallest subspace of $R/2R$ containing $V$ that is stable under multiplication by $\alpha$. If $U$ were proper, its annihilator would be a nonzero subspace of the dual stable under the transpose of multiplication by $\alpha$ and its inverse. At each of the $m$ positions, evaluation on $\alpha^i$ is nonzero on some functional in this annihilator. Otherwise invariance would make all its functionals vanish on every power, which spans $R/2R$. Thus a uniform functional of the annihilator has mean weight $m/2$. Every functional in the annihilator has Walsh coefficient one under $\mu_s$. Equation (4) bounds its weight by $(2^t-1)r/\gamma_t$. Consequently, if $U$ is proper then $2(2^t-1)\log_2Y\ge\gamma_t(n-d+1)$. As $d\le\log_2Y$, this gives (1).

If $U=R/2R$, the spaces $V+\alpha V+\cdots+\alpha^k V$ increase strictly until stable, hence fill $R/2R$ by $k=d-1$. Each shifted witness is a single signed word and has width at most $m+d-1=n$. Its normalized residue is the corresponding power shift, so $D_{s-1}$ spans the entire residue ring in this case. The shift argument can change the reference word. The count (5) uses the same reference throughout.

For a concrete punctured cube in rank one, take one copy of the integer $1$ for each nonzero row $v\in\mathbb F_2^t$. At this position set $u_{j,v}=v_j$ and set $x_v$ to the parity of the sum of the entries of $v$. For a nonempty set $S$ of directions its corner minus the reference has value $\sum_{v\ne0}(-1)^{\sum_jv_j}(\bigoplus_{j\in S}v_j)$. Character orthogonality makes this zero for every proper $S$ and $-2^{t-1}$ for $S=[t]$. With independent copies on each coordinate of a basis, one can turn each coordinate's directions on or off and obtain every digit in $\mathbb F_2^d$ from the same reference. The repeated basis illustrates the exact divisibility of (3).

The unproved growth estimate would follow from a fixed level with a uniformly missing direction on the hard inputs. Large fibers force full span through the depths in (1); the theorem does not bound how late the first missing direction can be.
