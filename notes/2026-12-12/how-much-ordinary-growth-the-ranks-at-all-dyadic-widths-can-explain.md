# How much ordinary growth the ranks at all dyadic widths can explain

For $x\in\mathbb F_p^\times$ write $Y_t$ for the number of binary subset sums of its first $t$ powers and $s_t=\ln Y_t$. Let $V_t\subset\mathbb Q^t$ be the rational span of all actual signed returns, meaning differences of binary words of the same endpoint. Put $r_t=t-\dim V_t$. Let $a$ be the degree of the first nonzero signed return after trimming its end zeros, so that $Y_a=2^a$.

For any integers $2a\le b\le n$,

$$
 \sum_{2^j\le n,\ j\ge0} r_{2^j}
 \ \ll\ s_{2b}
       +\frac{1+\ln(n/b)}{\ln(1+\lfloor b/a\rfloor)}\,s_b .              \tag{1}
$$

The constant is absolute. In particular, when $n\ge4a$ the choice $b=\lceil\sqrt{an}\rceil$ bounds the whole sum by $O(s_{2b})$. Thus if the ranks at successive doublings together account for a fixed proportion of $s_n$, an interval of length $2\lceil\sqrt{an}\rceil$ already contains that proportion up to an absolute factor. All ranks and counts are at the original mark.

## Proof of the finite estimate

If $m\ge a$, form the product of the prime field and the rational quotient by $V_{2m}$, lifting each column to its residue and its class in the quotient. Binary equalities through width $2m$ hold in both coordinates. The shifts of the first return give an invertible recurrence, so every $a$ consecutive columns span the quotient. The second $m$-block therefore contains a basis of size $r=r_{2m}$. Reserving its binary cube leaves a set of size at least $Y_m/2^r$. The free-cube Brunn–Minkowski bound applied to that set and the full first block gives

$$
                  s_{2m}-s_m\ge r_{2m}\ln(3/2).                          \tag{2}
$$

For $r=0$ this follows from monotonicity. The degrees of the earliest dyadic widths with preceding half-width below $a$ sum to $O(a)$, which is $O(s_b)$. For the others through $2b$, (2) telescopes to $O(s_{2b})$. [Free-cube inequality and lifting signed returns](what-one-ordinary-doubling-reveals-about-the-rank-of-local-binary-returns.md#reserving-a-cube-while-keeping-the-other-endpoints)

After the first collision the codimensions are nonincreasing. Indeed $V_t+TV_t\subseteq V_{t+1}$, and the shift of a polynomial of maximal degree in the nonzero space $V_t$ increases its dimension by at least one. Also $r_b\ln(1+\lfloor b/a\rfloor)\le s_b$, by taking disjoint bases in successive $a$-site intervals at width $b$. The remaining dyadic widths contribute at most $(1+\log_2(n/b))r_b$. This proves (1) with the explicit upper bound $4a+s_{2b}/\ln(3/2)+(1+\log_2(n/b))s_b/\ln(1+\lfloor b/a\rfloor)$. The estimate controls arbitrary scale choices as well. The sequence $r_t$ increases as $t$ up to $a$ and then decreases weakly. Consequently

$$
 \sum_{i=1}^k \min(r_{t_{i-1}},r_{t_i})\ln(t_i/t_{i-1})
 \ \ll\ s_{2b}
       +\frac{1+\ln(n/b)}{\ln(1+\lfloor b/a\rfloor)}\,s_b              \tag{3}
$$

for every integer chain $1\le t_0<\cdots<t_k\le n$. The left side is bounded by the integral of $r_{\lfloor t\rfloor}\,dt/t$ over $[1,n]$. Before $2a$ this costs $O(a)$, and on each subsequent dyadic interval it costs at most $\ln2$ times its starting rank. [Disjoint bases in local windows, equation (4)](what-one-ordinary-doubling-reveals-about-the-rank-of-local-binary-returns.md#how-many-independent-equalities-already-fit-in-shorter-intervals)

Take now $n=\lceil\log_2 p\rceil$ and $\operatorname{ord}_p x>2n^2$. Suppose $s_n=(A+o(1))n/f$ attains the known growth floor, with $f=1/L(n)\to\infty$, $A=1$, where $L(n)$ is the smallest positive log Mahler measure among units of degree at most $n$. The same statement applies at a finite limiting Dobrowolski coefficient $A$, with $f=(\ln n/\ln\ln n)^3$. At every such sequence, $a\le s_n/\ln2=o(n)$ and the cancellation bound gives $s_t=o(s_n)$ for every $t=o(n)$. Taking $b=\lceil\sqrt{an}\rceil$ in (1) and (3) shows that even the accumulated ranks at all scales contribute $o(s_n)$. The actual dyadic increments telescope to order $s_n$, since $s_{2^{\lfloor\log_2 n\rfloor}}\ge s_n/2$. [Shorter supports at every extremal prime, equation (8)](what-cancelling-shared-binary-blocks-forces-at-the-original-width.md#a-short-free-prefix-at-every-extremal-prime)

## Identical local ranks and different rates at the same prime

For $1\le w\le N$ record the codimension $r_{N,w}$ of the span in $N$ sites of all returns supported in a single interval of at most $w$ sites. There are primes tending to infinity with two marks $x,y$ of order greater than $2n^2$, and integers $D\to\infty$, such that at **both** marks

$$
    r_{N,w}=\begin{cases}N,&w\le D,\\D,&w>D,\end{cases}
    \qquad 1\le w\le N\le n .
$$

These equalities hold over every coefficient field. At the same primes,

$$
            \frac{\ln Y_n(x)}n\longrightarrow\ln\tau,\qquad
            \frac{\ln Y_n(y)}n\longrightarrow\ln2,                      \tag{4}
$$

where $\tau=1.17628\ldots$ is Lehmer's Salem number. In particular the ranks at all windows can agree exactly when one scalar support has size $p^{\log_2\tau+o(1)}$ and the other has size $p^{1-o(1)}$.

The signed minimal polynomial of $\tau$ has degree ten. For a sufficiently large prime $q$ the positive root $\gamma=\tau^{1/q}$ has degree $D=10q$. In the fixed field $K=\mathbb Q(\tau)$, possible $q$th roots of $\tau$ are units of bounded degree and bounded height, a finite set, and each can work for at most one prime. If the degree of $\gamma$ over $K$ were $e<q$, its norm would give a $q$th power equal to $\tau^e$ and Bézout would make $\tau$ a $q$th power in $K$. Thus the minimal polynomial of $\gamma$ is obtained by substituting $T^q$ into that of $\tau$ and is itself signed. Compare it with the real multinacci root $\beta_D$ of $T^D-1-T-\cdots-T^{D-1}$. This signed polynomial is irreducible and all roots except $\beta_D$ lie in the open unit disk. The equation $(2-\beta_D)\beta_D^D=1$ gives $\beta_D\to2$. [Radical degree argument](what-all-prime-strides-in-a-short-logarithmic-interval-can-miss.md) · [Multinacci polynomial and its conjugates](../../solved-conjectures/research/lehmer-mahler-measure/exact-first-meeting-times-at-moving-multinacci-roots.md)

For a fixed algebraic unit $z$ let $h(z)=\lim_{t\to\infty}t^{-1}\ln Y_t(z)$ for native binary evaluations. Submultiplicativity gives the limit. The absolute value at each embedding $\sigma$ is at most $t\max(1,|\sigma z|)^{t-1}$. A fixed mesh of sufficiently small cubes separates distinct algebraic integers by the lower bound one on their nonzero absolute norm. The embedding box thus gives $h(z)\le\ln M(z)$. For a real $1<z<2$, the consecutive gaps of the sorted binary support are at most one. Adding a new weight $z^t$ puts two translates of the old support together, with gap between their spans at most $z^t-\sum_{i<t}z^i\le1$. The total span gives $h(z)\ge\ln z$. These bounds yield $h(\tau)=\ln\tau$ and $h(\beta_D)=\ln\beta_D$. The $q$ lanes in the word at $\gamma$ are independent over $K$ by the degree calculation, giving $h(\gamma)=h(\tau)$.

For each fixed pair choose sufficiently large primes splitting completely in their joint splitting field. Such primes have positive density in each sufficiently large dyad by Chebotarev. For each source the primes where a chosen reduction could have order at most $2n^2$ divide the product of the nonzero norms of $z^j-1$ over the indicated $j$, using the maximum width of the dyad. Its log absolute value is $O_z(n^4)$, so both orders can exceed $2n^2$. Furthermore, a nonzero binary difference at $z$ has log absolute norm at most $\deg(z)\ln n+(n-1)\ln M(z)<\ln p$ eventually, since both measures are strictly below two. For $\gamma$ one has $M(\gamma)=M(\tau)$. Thus all width-$n$ partitions at these primes agree with their respective native partitions. Choosing the primes successively large gives (4). [Simultaneous reduction and order bounds](a-small-expansion-rectangle-for-a-whole-window-of-dilates.md)

For either degree-$D$ source there is no return on $D$ or fewer consecutive sites. At any longer window the shifts of the signed minimal polynomial generate integrally all its fitting polynomial multiples, by monic division, and every actual return is such a multiple. The quotient is free over the integers of rank $D$. This proves the full rank comparison, including after changing the coefficient field.

At $p=1000033$ the marks $218428$ and $981808$ reduce $\tau$ and $\beta_{10}$, respectively. Their orders are $333344$ and $500016$. Their ranks agree at every $1\le w\le N\le15$, although their counts at width fifteen are $26776$ and $32688$. These finite values can be checked by starting from $\{0\}$ and adjoining the translate by the next power at each step. The two counts at width fifteen agree with the respective native counts from the same recursion modulo the monic degree-ten polynomials. Therefore no extra binary equalities occur through that width.

## Even vanishing relative doubling losses above a prescribed cutoff

Suppose Lehmer's conjecture fails and fix any integer schedule $b(n)\to\infty$ with $b(n)\le n$. There are simultaneous high-order marks as above at which the rates in (4) instead tend to **zero and $\ln2$**. Their local ranks agree over both $\mathbb Q$ and $\mathbb F_p$ for every $b(n)\le w\le N\le n$. At each mark the total relative loss tends to zero uniformly over all chains of integer multiples in this range,

$$
 \sum_{i=1}^k \ln\left(\frac{(t_i/t_{i-1})s_{t_{i-1}}}{s_{t_i}}\right)
       =o(1),\qquad b(n)\le t_0<\cdots<t_k\le n,\quad t_{i-1}\mid t_i . \tag{5}
$$

Choose units $\alpha_i$ with positive $\ln M(\alpha_i)\to0$. Each has a nonzero signed multiple of its minimal polynomial, by the embedding box and $M(\alpha_i)<2$. Let $G$ be the monic gcd of all its native signed returns. A finite family already realizes $G$ by descent in degree. Its degree $D$ is at least $\deg\alpha_i$ and tends to infinity because in bounded degree the bounded-measure unit polynomials form a finite set. Compare $\alpha_i$ with $\beta_D$.

For the fixed slow source, choose a signed relation of degree $a$ and a length $w_0$ containing it and every member of the finite gcd family. For $w_0+a\le w\le N$, the shifts of these returns span exactly all fitting multiples of $G$ over $\mathbb Q$. Indeed, modulo the degree-$a$ relation their remainders generate the ideal of $G$ using shift exponents below $a$. The fitting shifts of the first relation supply the kernel. This holds over all but finitely many prime characteristics for this source by clearing the denominators in a Bézout identity for the finite gcd family. Every other native return is divisible integrally by $G$. Thus both marks have codimension exactly $D$ throughout the stated range once $b(n)$ exceeds this fixed threshold.

The rate $h(\alpha_i)$ is positive since at a conjugate of modulus above one a sufficiently spaced subsequence of powers has distinct binary sums by geometric domination. It is at most $\ln M(\alpha_i)$. For either fixed source and any $\epsilon>0$, convergence to its positive rate gives $h(z)\le s_t/t\le(1+\epsilon)h(z)$ at all sufficiently large native widths. Choose the splitting prime at each stage so large that this applies starting from $b(n)$ with $\epsilon=1/i$, the local ranks have stabilized, and all binary partitions lift. Each summand in (5) is nonnegative by submultiplicativity, and the sum telescopes to $\ln((s_{t_0}/t_0)/(s_{t_k}/t_k))\le\ln(1+1/i)$. The rate separation therefore persists even with near-perfect relative multiplication at every tested scale and a vanishing **total** loss across those scales.
