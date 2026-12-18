# Exponential growth on every separated set at most spacing scales

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $x$ of order at least $n$ modulo $p$. For a nonempty finite set $I$ of positions let
~~~math
    Y_I=\sum_{i\in I} B_i x^i,\qquad
    A_I=-\ln\max_y\Pr(Y_I=y),\qquad S_I=\ln|\mathop{\mathrm{supp}}Y_I|
~~~
using independent fair bits. A single integer width $w$ as subscript means $[0,w)\cap\mathbb Z$. Put $u=(\ln 2)/2$ and $L=\lfloor\log_2 n\rfloor$.

**Theorem.** Fix any integer $1\le l\le L$. At every sufficiently large prime, for every such $x$, all but $O(l\ln\ln n)$ of the integers $0\le j\le L-l$ have the following property simultaneously for all $I$.
~~~math
 \begin{gathered}
   \max I-\min I\le 2^{j+l}-2^j,\qquad
         |i-i'|\ge2^j\quad(i\ne i'\text{ in }I)

     \\ \Longrightarrow\qquad
                  S_I\ge A_I\ge \frac{\ln 2}{192}|I|.                 \tag{1}
 \end{gathered}
~~~
All implied constants are absolute. In particular, if $l=o(\ln n/\ln\ln n)$, the proportion of exceptions tends to zero. On each successful scale this gives an exponential bound on **every** subset of the first $2^l$ powers of $x^{2^j}$. It also covers arbitrary unequal spacings. The exceptional scales can depend on $p,x,l$.

Define $\Lambda_I$ to be the lattice of integer relations among the indicated powers of $x$ modulo $p$. Write
~~~math
 \begin{aligned}
   B_I(t)&=\min_{M\subseteq\Lambda_I}
          \big((|I|-\mathop{\mathrm{rank}}M)t+\ln\det M\big),
   \\ \lambda_w&=\min_{0\ne M\subseteq\Lambda_w}
                          \frac{\ln\det M}{\mathop{\mathrm{rank}}M},
          \qquad c_w=\min(u,\lambda_w).
 \end{aligned}
~~~
Determinants are covolumes in the respective spans, with determinant one in rank zero. The minima exist by discreteness and $\lambda_w>0$ since a determinant-one integer lattice would contain a coordinate vector by Cauchy–Binet. The $c_w$ are nonincreasing by padding. Use the [comparison for arbitrary abelian groups](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md)
~~~math
               A_I\le S_I\le2B_I(u)\le96 A_I.                         \tag{2}
~~~

**Spacing inequality.** For $1\le w\le N\le n$ and any $I$ with gaps at least $w$ and span at most $N-w$,
~~~math
            \frac{B_I(u)}{u|I|}\ge\frac{c_N}{c_w},\qquad
            \frac{A_I}{|I|}\ge\frac{\ln2}{96}\frac{c_N}{c_w}.          \tag{3}
~~~
The spacing condition ensures that translates of a block of width $w$ do not overlap. The estimate can be very small for the consecutive positions at width $n$, for which $w=1$ and $c_1=u$.

## Tensoring two lattices of relations

Suppose $E,I$ are sets of positions of sizes $m,s$, respectively. Let $M\subseteq\mathbb Z^E$ and $D\subseteq\mathbb Z^I$ be lattices of relations with respective codimensions $k,b$, and suppose $M$ is saturated in $\mathbb Z^E$. The lattice in $\mathbb Z^{E\times I}$ given by
~~~math
        U=M\otimes\mathbb Z^I+\mathbb Z^E\otimes D
~~~
consists of relations on the products $x^e x^i$. We have
~~~math
       \mathop{\mathrm{rank}}U=ms-kb,\qquad
         \ln\det U=b\ln\det M+k\ln\det D.                              \tag{4}
~~~
Indeed the first summand is saturated with determinant $(\det M)^s$. Projecting off its span gives $\pi\mathbb Z^E\otimes D$, where $\pi$ projects off the span of $M$. The projected coordinate lattice has rank $k$ and determinant $1/\det M$ by completing a basis of $M$ to a unimodular basis. The tensor product of bases has Gram matrix the Kronecker product of the Gram matrices. Thus the image has rank $k(s-b)$ and determinant $(\det M)^{-(s-b)}(\det D)^k$. The projection kernel on $U$ is the first summand by saturation. Multiplying covolumes proves (4), including for nonsaturated $D$.

## A lattice of least determinant per rank

If $c_w=u$, then $B_I(u)\ge c_N s$ simply by translating and padding into the first $N$ positions. Now suppose $\lambda=\lambda_w<u$. Choose an attaining lattice $M$, retaining only its active coordinates $E$, those appearing nontrivially in some relation in $M$. Put $m=|E|$, $`h=\mathop{\mathrm{rank}}M`$ and $k=m-h$. We have $k>0$ because full rank on $E$ costs at least $\ln p\ge nu$. Also $M$ is primitive in the relation lattice by optimality. Its saturation index in the coordinate lattice divides $p$ and is at most $\det M=e^{\lambda h}<p$, so it is saturated there too.

The [coordinate projection argument in (10)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) gives
~~~math
       \frac{k}{2}\ln\frac1{1-e^{-2\lambda}}\le\lambda h,\qquad
                \lambda\frac{m}{k}\ge\ln2.                            \tag{5}
~~~
In detail, every coordinate functional on $M$ has nonzero integer image, and the kernel has determinant at least $e^{\lambda(h-1)}$. Its orthogonal quotient therefore has length at most $e^\lambda$. The coordinate vector projects into the span of $M$ with norm at least $e^{-\lambda}$. Each complementary projection has norm at most $\sqrt{1-e^{-2\lambda}}$, and $k$ independent ones have volume at least $1/\det M$. This proves the first inequality. The second uses $e^{-2\lambda}(1-e^{-2\lambda})\le1/4$.

For any relation lattice $D$ on $I$, translate so that $E+I$ fits in the first $N$ positions. All $ms$ sums are distinct by the gap condition. Thus (4) gives
~~~math
            c_N(ms-kb)\le b h\lambda+k\ln\det D.
~~~
The same proof works under just the distinctness and span conditions on $E+I$. Put
~~~math
            \tau=c_N+h\lambda/k\ge u,\qquad
            B_I(\tau)\ge c_N m s/k .                                 \tag{6}
~~~
Here $\tau\ge u$ follows from (5) and $\lambda<u$. The inequality follows by minimizing over $D$. Since $B_I$ is concave in its parameter and $B_I(0)=0$, we get
~~~math
         \frac{B_I(u)}{u s}\ge \frac{c_N m}{k\tau}
                    \ge\frac{c_N}{\lambda},
~~~
using $c_N\le\lambda$. This and (2) prove (3).

## Summing over the spacing scales

For $0\le j\le L-l$ let $\rho_j$ denote the minimum of $B_I(u)/(u|I|)$ over nonempty $I$ as in (1). This is finite after translation of the first position to zero. By (3) and monotonicity,
~~~math
     \sum_{j=0}^{L-l}\ln(1/\rho_j)
         \le\sum_{j=0}^{L-l}\ln\frac{c_{2^j}}{c_{2^{j+l}}}
         \le l\ln\frac{u}{c_n}.                                       \tag{7}
~~~
Each consecutive logarithmic decrease is charged at most $l$ times.

We have $c_n\gg(\ln\ln n/\ln n)^3$. Indeed if $c_n$ is small then $B_n(u)/n\ll c_n$ by [estimate (10)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier). By [the lift and (4)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) a nontorsion unit of degree at most $n$ has log measure at most $B_n(u)/n$. Now use [Dobrowolski's bound in Voutier's form](https://arxiv.org/pdf/1211.3110#page=2) and fixed-degree separation. Thus (7) is at most $l(3\ln\ln n-3\ln\ln\ln n+O(1))$. An exception to (1) costs at least $\ln2$ by (2), proving the count.

## Nearly full binary growth across a small relative decrease

Suppose $\lambda=c_w$ tends to zero and write $\eta=1-c_N/c_w$. Then for the same $I$ the collision probability satisfies, with absolute constants,
~~~math
   -\frac1s\ln\Pr(Y_I=Y_I')\ge
               \ln2-O\left(\eta+\exp(-c/\sqrt\lambda)\right),          \tag{8}
~~~
where $Y_I'$ is an independent copy. This is also a lower bound for $S_I/s$ by Cauchy–Schwarz.

Indeed (6) gives $B_I(\tau)\ge(1-\eta)\tau s$. Take a greatest-rank minimizing sublattice $D$ at parameter $\tau/2$. If its rank is $r$, testing it at $\tau$ and comparing at $\tau/2$ with the zero lattice gives
~~~math
       (1-\eta)\tau s\le B_I(\tau)\le \tau s-r\tau/2,
                    \qquad r\le 2\eta s.
~~~
Project $\Lambda_I$ off the span of $D$ to $\Gamma$. Every rank-$`j`$ sublattice of $\Gamma$ has determinant at least $e^{j\tau/2}$ by lifting and optimality. For the collision probability, the independent differences take values $0,\pm1$ with probabilities $1/2,1/4,1/4$. Hence
~~~math
   2^s\Pr(Y_I=Y_I')
        \le\sum_{v\in\Lambda_I}2^{-\|v\|^2}
        \le\bigg(\sum_{a\in\mathbb Z}2^{-a^2}\bigg)^r
                  \sum_{v\in\Gamma}2^{-\|v\|^2}.
~~~
The second bound uses the Gaussian sum over the fibers, maximized at the centered translate. The centered sum on $D$ is bounded by that on $\mathbb Z^r$ by retaining $r$ independent coordinates. By the [weakly stable Gaussian estimate (2)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) the last sum has log at most $-s\ln(1-\exp(-c_0e^\tau))$ with an absolute $c_0>0$. Finally (5) gives $e^\tau\ge(1-e^{-2\lambda})^{-1/2}$, proving (8).

When $\eta=0$ every relation on $I$ has Euclidean norm at least $e^\tau$ unless it is zero, directly by (6). In particular the sums are all distinct if $s<e^{2\tau}$.
