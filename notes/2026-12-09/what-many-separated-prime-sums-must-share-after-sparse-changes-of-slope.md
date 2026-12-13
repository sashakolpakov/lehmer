# What many separated prime sums must share after sparse changes of slope

Let $n=\lfloor\log_2p\rfloor$ and let $R_k$ be the least nonzero circle distance of a signed sum on original sites $k,\ldots,n-1$ at a multiplier $y\ne0$. Suppose $R_k>1$. Write $K=|S_{n-k}(y)|$ for the ordinary retained support size before scaling by $y^k$. Its points after scaling have mutual distances at least $R_k$, so $K\le p/R_k$. The absence of a tail equal to one makes all distinct $k$-separated binary words of width at most $n-k$ distinguishable modulo $p$. [Separated-word collision lemma](how-widely-separated-ones-force-a-small-nonzero-signed-tail.md)

Fix any set of $h\ge2$ distinct nonnegative site offsets $H$ in $[0,L]$, with $L<n-k$. These offsets may depend on the prime and the multiplier. There is one explicit collection of separated subset sums $A\subset\mathbb F_p$ for which **all** the following bounds hold simultaneously:
```math
 \begin{gathered}
    |A|\ge \exp\!\left(t_s\left\lfloor\frac{n-k-L}{b}\right\rfloor\right),
 \quad b=h(h-1)+1,\quad s=\left\lceil\frac{k+b-1}{b}\right\rceil,
    \\ |A+\xi A|\le K,\qquad
    \xi=y^{-u}\sum_{v\in H\setminus\{u\}}d_v y^v,\quad
    u\in H,\quad d_v\in\{-1,0,1\}.
    \tag{1}
 \end{gathered}
```
Here $t_j>0$ solves $e^{-jt_j}+e^{-t_j}=1$. One may take any positive integer $b$ exceeding twice the number of distinct positive differences of the offsets. At fixed $h$ one has $t_s/(b t_k)=1-O_h(1/\ln k)$ as $k\to\infty$. Thus near the separated-word threshold, a single set whose size has nearly the whole separated-word exponent has small mixed sumsets for every scalar in (1). The bound depends on the number of offsets and their total span; it does not grow with the individual gaps between offsets.

## Constructing the prime points

Divide the first $n-k-L$ sites into consecutive blocks of $b$ sites, discarding the unfinished block. Choose one site per block in increasing block order. Avoid creating a difference in the set of positive differences of $H$. For each forbidden difference $d$, subtracting $d$ from the current block meets at most two earlier blocks; each contains one selected site. Thus at most $`2|\{v-u:v>u,\ u,v\in H\}|<b`$ positions are excluded. Write $J$ for the resulting sites. The shifts $v+J$ for different $v\in H$ are pairwise disjoint.

On $J$ take all ordinary bit patterns whose selected **block indices** have separation at least $s$. Their selected physical sites differ by at least $bs-(b-1)\ge k$. Taking their readings at $y$ gives $A$, with no identifications. Its size is exactly the separated-word count on $\lfloor(n-k-L)/b\rfloor$ blocks, proving (1)'s lower bound. For fixed $b$, the asymptotic ratio follows from $j t_j=\ln j-\ln\ln j+o(1)$.

For the upper bound write $P(T)=\sum_{v\ne u}d_v T^v$. If $F,G$ are any two of the chosen binary words on $J$, then
```math
   \sum_{v:d_v=-1}\ \sum_{j\in J}T^{v+j}+ T^u F(T)+P(T)G(T)
```
is an ordinary binary word of degree below $n-k$. Indeed its different offset windows are disjoint, with the background ones at negative offsets removed only when a selected bit of $G$ is present. Its prime values are a fixed translate of $y^u(A+\xi A)$. This proves the assertion simultaneously for all choices of the polynomial. In particular for every nonzero such $\xi$,
```math
                           |A-A|\le K^2/|A|.
```
For example choose for each difference $d$ one pair $a_d,b_d$ representing it. The pairs $(a_d+\xi c,b_d+\xi c)$ for $d\in A-A$ and $c\in A$ are all distinct in $(A+\xi A)^2$.

## Simultaneous collisions with many different original words

Write $M=|A|$. Fix $r\ge2$ and a nonzero scalar $\xi$ from (1). If $M^2/K\ge4r$, there are $r$ distinct points $a_1,\ldots,a_r\in A$ such that
```math
              \left|\bigcap_{i=1}^r(A+\xi a_i)\right|
                   \ge \frac{M^r}{4^r K^{r-1}} .
              \tag{2}
```
At every point in the intersection all $r$ prime decompositions give **different actual binary words** in the preceding construction. The differing $a_i$ correspond to different choices of $G$, and at least one coefficient of $P$ is nonzero. For an offset $u$ different from the support of $P$ and a fixed algebraic $v$ with $P(v)=0$, the critical readings of the resulting words depend only on $F(v)$ and the background.

To prove (2), for each $x\in A+\xi A$ let $d_x$ count its decompositions; $\sum_x d_x=M^2$. Points with $d_x\ge M^2/(2K)$ account for at least $M^2/2$ of this sum. At each such point there are at least $(d_x/2)^r$ ordered choices of $r$ distinct columns. The power mean inequality over at most $K$ points gives a total of at least $M^{2r}/(4^r K^{r-1})$ ordered choices counted with the common point. There are at most $M^r$ column tuples. This proves the bound. The same argument works with $A$ and $\xi A$ interchanged.

For instance take $`H=\{0,1,2,k\}`$, $k\ge3$, and $u=2$ with $P(T)=T+T^k-1$. At high order at least one of this polynomial evaluated at $y$ or the polynomial with reversed exponents evaluated there is nonzero, since a common root forces $y^6=1$. Reflecting the whole offset set handles the latter case. For any fixed $r$, and for $k$ sufficiently large in terms of $r$, suppose along a sequence of primes that $K\le \exp((1+\delta)n t_k)$ with $k$ fixed. If $L$ is fixed on that sequence, (2) supplies $r$ columns sharing at least
```math
   \exp\!\left(n t_k\big[1-O_h(r/\ln k)-(r-1)\delta\big]-O_{k,h,L,r}(1)\right)
```
different ordinary residues (up to the same scalar and translation); the bound applies whenever the exponent is positive and $n$ is sufficiently large. At these residues the same $r$ words $G$ give distinct representations alongside words $F$ that vary with the residue. This is stronger than locating a family of arbitrary pairwise collisions in one fiber. It provides simultaneous near invariance and multiple representations at many residues; it does not establish a fixed growth exponent for the full original support.

## One prime fiber with distinct readings in both real directions

Let $k\ge4$, $n>5k$, and write $q=q_k$ for the positive root of $q+q^k=1$, with $\lambda=1/q$. Suppose $R_k>1$, the order of $y$ exceeds $2k$, and
```math
                         1-y-y^k\ne0,\qquad 1+y^{k-1}-y^k\ne0.
```
There is one prime residue with at least
```math
       \frac{\exp\!\left(2t_s\left\lfloor (n-5k)/49\right\rfloor\right)}{K},
                   \qquad s=\left\lceil (k+48)/49\right\rceil,             \tag{3}
```
ordinary binary representatives whose $q$ readings are pairwise distinct and whose $\lambda$ readings are also pairwise distinct. The same representatives work for both readings.

Use the signed polynomial $P(T)=D(T,T^k)/T^2$, where
```math
               D(X,Z)=(1-X-Z)(XZ-X-Z)(X-Z)(1+X)(1+Z).
```
Its twelve coefficients after specialization have magnitude one, its degree is $4k$, and $P(q)=P(\lambda)=0$. The conditions on $y$ give $P(y)\ne0$. Add the thirteenth offset $u=2k$ to its support to form $H$. Before specialization and division by $T^2$, this extra site is $(2,2)$. The offsets remain distinct at $k=4$ by substitution and at $k>4$ by distinct first coordinates modulo $k$ whenever the first coordinates differ. In the bivariate difference set of the thirteen sites, the numbers of first coordinates at second coordinates $0,1,2,3,4$ are respectively $9,6,7,4,3$. Negation supplies the negative second coordinates, giving $9+2(6+7+4+3)=49$ difference vectors. Thus at most 24 positive differences occur in $H-H$, and the construction of $J$ above works with $b=49$. [Twelve-site polynomial and its two critical curves](bounded-weight-switches-on-both-critical-reading-curves.md)

Let $\mathcal A$ be the separated words on $J$ used in (1), with $M=|\mathcal A|=|A|$, and let $U$ be the fixed background of ones on the negative offsets of $P$ translated by $J$. Form the $M^2$ ordinary words
```math
                  W_{F,G}(T)=U(T)+T^uF(T)+P(T)G(T),
                         \qquad F,G\in\mathcal A.
```
For fixed $F$ their prime readings are all distinct as $G$ varies, since $P(y)\ne0$ and evaluation on $\mathcal A$ is injective at $y$. There are at most $K$ prime readings altogether. Some residue is attained by at least $M^2/K$ pairs, and the first words $F$ in those pairs are all different. At $q$ their readings are $U(q)+q^u F(q)$. To see injectivity, take two distinct separated words, and let $i$ be their first differing site. The word containing site $i$ contributes at least $q^i$ from that site onward. The other word contributes strictly less than $q^{i+1}/(1-q^k)=q^i$, since it is finite. Reversing words on the common width preserves separation and shows that evaluation at $\lambda$ is injective as well. The readings of $W_{F,G}$ there are $U(\lambda)+\lambda^u F(\lambda)$. This proves (3). Multiplying every word by $T^k$ puts it on the original tail without changing the incidence count.

The logarithm of the numerator in (3) is $2nt_k-O(nt_k/\ln k+kt_k+1)$ as $k$ grows, because $b=49$ is absolute and the span loss is exactly $5k$. For example, fix $\delta>0$ and take $k$ sufficiently large in terms of $\delta$. If $K\le\exp((2-\delta)nt_k)$ and $n/k$ is sufficiently large in terms of $\delta$, then this one prime fiber has at least $\exp(\delta nt_k/2)$ representatives distinct in each real reading.

For a prescribed $k$, a high-order mark on either displayed critical curve makes $P(y)=0$. If the pair of real readings may vary among three specified pairs, every mark of order greater than $2(k+2)$ is covered when $n>5(k+2)$ and $R_k>1$. Choose $j$ from $k,k+1,k+2$. At most one of these indices solves $y^j=1-y$ and at most one solves $y^{j-1}(y-1)=1$, since the three consecutive powers are distinct. For a remaining $j$ apply (3) with $q_j,1/q_j$, using $R_j\ge R_k$ and $|S_{n-j}(y)|\le K$. Replacing $k$ by $j\le k+2$ changes $t_k$ by a relative $O(1/k)$, as follows by implicit differentiation of $e^{-xt_x}+e^{-t_x}=1$, so the stated large-$`k`$ exponent and error still apply.
