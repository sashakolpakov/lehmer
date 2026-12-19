# One collision on two translated progressions by keeping the whole alphabet

One binary collision suffices in the criterion below, even if the two progressions are far apart and their common stride is arbitrary. For example put $n=2^k$ and let $u$ be the log binary count per site. For any fixed $\epsilon>0$ we can allow two progressions of $u n/k^{3+\epsilon}$ steps and total span $n/k^{2+\epsilon}$. For a suitable denominator of large measure both allowances increase by a factor of order $k$.

The key estimate is a bound for the degree of a power coming from **one** rational identity. In the [earlier denominator calculation](../2026-12-17/two-residue-classes-and-a-pole-of-the-rational-row-ratio.md#counting-modulo-the-whole-denominator), making the auxiliary digits large incurs a cost depending on the coefficients of the denominator. Here the row choices recover the entire cost of the alphabet in the embedding bound. This permits row degrees close to the degree of the power even if the denominator has very large coefficients.

## A test at the original prime size

Use primes $p$ of $n=2^k$ bits and multipliers $y$ of order at least $n$. Write

~~~math
 u=\frac1n\ln\left|\left\{\sum_{i=0}^{n-1} b_i y^i:
                                      b_i\in\{0,1\}\right\}\right|,
                     \qquad R_k=\min_{p,y}u .
~~~

Fix $\epsilon>0$. Uniform exponential growth follows if, for some fixed $C,\tau>0$, at every sufficiently large $k$ with $R_k<\tau$ there is a pair satisfying

~~~math
              u\le\left(1+\frac{C}{k(\ln\ln k)^2}\right)R_k           \tag{1}
~~~

with a collision of the following kind in the first $n$ positions. Partition the differing sites of two distinct words of equal value into two nonempty sets, each in a progression of at most $m$ steps with the same positive stride $q$. Write $E$ for the span of the union, the largest site minus the least. It is sufficient that

~~~math
                    m\le \frac{un}{k^{3+\epsilon}},
           \qquad   E\le \frac{n}{k^{2+\epsilon}} .                   \tag{2}
~~~

There is no restriction on whether the progressions overlap or belong to distinct classes modulo $q$. In particular the test includes two ordinary intervals.

Here is a stronger version that credits cancellation and the size of the reduced denominator. Shift the difference polynomial to start at zero and write the two parts as

~~~math
          A(X^q)-X^h B(X^q),\qquad A(0),B(0)\in\{-1,1\},
                  \qquad h>0.
~~~

Thus $h$ is the distance between the two first occupied sites. Reduce $A/B=U/V$ with coprime integral numerator and denominator and $V$ monic. Put

~~~math
         t=\max(\deg U,\deg V),\qquad J=1+\ln M(V),
                    \qquad L_k(u)=\frac{un}{k^{2+\epsilon}},
~~~

where $M$ denotes Mahler measure. In place of (2) one can use

~~~math
 \boxed{\displaystyle
       m\le L_k(u),\qquad
       t\le \frac{J}{k} L_k(u),\qquad
       h+qt\le J\frac{n}{k^{2+\epsilon}} .}                           \tag{3}
~~~

Indeed (2) implies (3) with $\epsilon/2$ in place of $\epsilon$ for all large $k$, since $h+qt\le 2E$. For example, if $M(V)\ge n^\delta$ for some fixed $\delta>0$, one can allow $m\le un/k^{2+\epsilon}$ and $E\le n/k^{1+\epsilon}$ by the same adjustment.

The hypothesis that such witnesses exist at small rates remains open. In contrapositive form, under failure there are infinitely many $k$ at which **every** pair in (1) avoids **every** collision of type (3). The [common stride theorem](one-common-stride-for-all-collisions-on-two-long-stride-rows.md) also allows the two rows to range across the whole word when two incompatible representations can be found. The test here uses no comparisons between representations.

## Counting with a large auxiliary alphabet

First take any monic $V\in\mathbb Z[T]$ of degree $t\ge1$, and an integer $l>t$. For every integer $`K\ge 2(1+\|V\|_1)`$ the polynomials of degree below $l$ with integer coefficients between zero and $K$ represent at least

~~~math
         (K/2)^t M(V)^{l-t}\binom lt^{-1/2}                            \tag{4}
~~~

distinct classes modulo $V$. Here $`\|V\|_1`$ is the sum of absolute coefficients.

To prove this, let $P$ be the matrix of reduction to the power basis modulo $V$ on coefficient vectors of length $l$. As in the [whole denominator argument](../2026-12-17/two-residue-classes-and-a-pole-of-the-rational-row-ratio.md#counting-modulo-the-whole-denominator), some $t$ columns have determinant of absolute value at least $M(V)^{l-t}\binom lt^{-1/2}$. Indeed writing $P=[I,B_0]$, the matrices $[-B_0;I]$ and the first $l-t$ shifts of $V$ give integer bases of the same kernel. Their column volume is $\sqrt{\det(PP^{\mathsf T})}$. The volume of the shifts is at least $M(V)^{l-t}$ by Jensen applied to successive orthogonal residuals, each a monic multiple of $V$. Apply Cauchy–Binet.

Let $Z=P[0,1]^l$. Its volume is at least the absolute value of this minor. Round the coordinates of every point in $(K/2)Z$ upwards. The resulting integer points belong to $(K/2+1)Z$ since $Z$ contains the unit cube by the first $t$ columns. Each rounding cell has volume at most one. This gives at least the number (4) of integer points.

Each such point has a real lift in $[0,K/2+1]^l$ and an integer lift by the first $t$ columns. The difference belongs to the real span of the shifts of $V$. Rounding its shift coefficients to nearest integers gives an integer lift within $`\|V\|_1/2`$ in each coordinate of the real lift. The integer coordinates thus lie between $`-\lfloor\|V\|_1/2\rfloor`$ and $`K/2+1+\|V\|_1/2`$. Add $`\lfloor\|V\|_1/2\rfloor`$ to every coordinate of every lift, which puts them all in $[0,K]^l$ by the assumption on $K$. This common translation preserves distinctness, proving (4).

## A degree bound from the rational identity

Suppose $\alpha$ is a nontorsion algebraic unit, $H=\ln M(\alpha)$ and $d=\deg\alpha$. Let $\beta=\alpha^q$ have degree $D$, and put $a=d/D$. Suppose

~~~math
            \alpha^h=U(\beta)/V(\beta),\qquad h,q>0,
                \qquad \deg U=\deg V=t\ge1,                          \tag{5}
~~~

where $U,V$ are coprime integral polynomials, $V$ is monic and $\ln M(V)$ is at least the logarithm of the plastic number. Then with $J=1+\ln M(V)$, either

~~~math
 \boxed{\displaystyle
        D\ll\frac{t\ln(2D)}{J}
        \quad\text{or}\quad
        d\ll\frac{(qt+h)H}{J}.}                                      \tag{6}
~~~

Here we require $t\le D/4$ and the constants are absolute. No bound on the coefficients of $U,V$ is needed.

Put $r=1+\lfloor D/(2t)\rfloor$ and $l=D-(r-1)t$, so $l\ge D/2$. Form

~~~math
                   \sum_{j=0}^{r-1}\alpha^{hj} F_j(\beta).
~~~

Take the polynomials $F_j$ of degree below $l$, with digits between zero and $K$ as in (4). For each $j>0$ retain one representative of every distinct class modulo $V$. For $j=0$ retain **all** $(K+1)^l$ choices.

All resulting values are distinct. In a collision with largest differing index $j$, clear the denominator $V^j$ using (5). The polynomial difference then has degree at most $l-1+jt<D$ and vanishes at $\beta$, so is identically zero. For $j>0$, reduce modulo $V$ over the rationals. Only the top difference multiplied by $U^j$ remains. Coprimality and monicity force the difference to vanish modulo $V$ over the integers, a contradiction. For $j=0$ the polynomial identity already contradicts distinctness.

The values belong to the integers of $\mathbb Q(\beta)$ by (5). Under each embedding their absolute values are bounded by

~~~math
              Klr\max(1,|z|)^{q(l-1)+h(r-1)}
~~~

for any conjugate $z$ of $\alpha$ extending the embedding. Summing $\ln^+|z|$ over those embeddings gives $H/a$ since each has $a$ extensions with the same modulus. Boxes of side $1/3$ in real and imaginary coordinates separate distinct values by the nonzero integer norm. Thus the logarithm of the number of values is at most

~~~math
            D\ln(8Klr)+\big(q(l-1)+h(r-1)\big)H/a.
~~~

By (4) it is at least

~~~math
     D\ln K+(r-1)(l-t)\ln M(V)
            -(r-1)\left(t\ln2+\tfrac12\ln\binom lt\right).
~~~

The alphabet term is exactly $D\ln K$ in both bounds because $l+(r-1)t=D$. Subtracting it gives

~~~math
             \frac{D^2 J}{t}
                 \ll D\ln(2D)+(qD+hD/t)H/a .
~~~

Here $l-t\ge D/4$, $r-1\asymp D/t$ and $\ln M(V)\gg J$. According to which term on the right is larger we obtain (6).

## From the test to a smaller degree

Suppose uniform growth fails. Write $s_j$ for the minimum log number of binary sums per site at length $2^j$ on nontorsion algebraic units. Then $s_j\downarrow0$ and $R_k\to0$. Call $j$ marked if $s_j-s_{j+1}>1/j$. By the [comparison used for a single progression](one-collision-at-the-original-prime-size-on-any-short-progression.md#a-large-one-step-decrease-would-force-an-unbounded-relative-price), for some fixed integer $A_0$ and all sufficiently large $k$ with $k,\ldots,k+A_0-1$ unmarked, $R_k=s_k$. Every pair satisfying (1) there has a lift $\alpha$ with $H\le u$, $d<n$ and $d\ln n=o(n)$. Every signed return in the original word lifts exactly by the norm bound. As $H\to0$, the lift is reciprocal by [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169).

For a witness as in (3) take $\beta,D$ as in (5). We claim that there is a nontorsion unit $\gamma$ with

~~~math
           \ln M(\gamma)\le u,\qquad
                        \deg\gamma\ll L_k(u).                        \tag{7}
~~~

Whenever $D\ll L_k(u)$ this follows by [taking the relative norm](one-marked-progression-at-a-sparse-sequence-of-widths.md#removing-the-stride-by-a-norm) of $\alpha$ to $\mathbb Q(\beta)$. We may therefore suppose $D>4m$. The evaluations $A(\beta),B(\beta)$ are nonzero and give the identity (5) after cancellation.

By reciprocity the same relation holds on replacing $\alpha,\beta$ by their inverses. Multiplication gives

~~~math
                U(T)U(1/T)=V(T)V(1/T)
~~~

at $\beta$, hence identically since the cleared degree is at most $2m<D$. Both constant terms are nonzero, so the two degrees agree by comparing the outer powers. The ratio is nonconstant since a constant would be a sign by $A(0),B(0)$, contradicting nontorsion. No irreducible factor of $V$ is reciprocal, since such a factor would divide $U$ by the identity and reversal. Thus $\ln M(V)$ satisfies the lower bound in (5) by Smyth's theorem.

Apply (6). Its first alternative implies $D\ll L_k(u)$ by $\ln(2D)\ll k$ and (3). Its second gives $d\ll L_k(u)$ by $H\le u$ and (3), so $\gamma=\alpha$ works. This proves (7).

## Using the relative error at earlier widths

Take $w=\lfloor(\epsilon/2)\log_2 k\rfloor$. The embedding box count at $\gamma$ and width $2^{k-w}$ gives

~~~math
          s_{k-w}\le u+O\left(\frac{k L_k(u)}{2^{k-w}}\right)
                    \le u\big(1+O(k^{-1-\epsilon/2})\big).
~~~

Consequently at all the unmarked windows used above,

~~~math
          \ln(s_{k-w}/s_k)
                     \ll \frac{1}{k(\ln\ln k)^2}+k^{-1-\epsilon/2}.
                                                                         \tag{8}
~~~

If there were infinitely many marks, infinitely many of them would be followed by at least $A_0$ unmarked indices. Otherwise the marked gaps would eventually be bounded, contradicting summability of the absolute decreases. Taking $k$ immediately after such a mark contradicts (8), since $s_{k-w}-s_k>1/(k-1)$ while the right side forces $s_{k-w}-s_k=o(1/k)$.

Thus (8) holds eventually everywhere. Divide by $\ln k$ and sum. The right side has finite sum. On the left every sufficiently late decrease $\ln(s_{j-1}/s_j)$ occurs with total weight bounded below by a positive constant depending on $\epsilon$, already by using $j\le k<j+\lfloor(\epsilon/2)\log_2 j\rfloor$. This contradicts $s_j\to0$. It proves the test, leaving open how to force a witness at small rates.
