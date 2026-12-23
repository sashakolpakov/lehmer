# Counting all annuli of a binary recurrence without separating the roots

## The support gain

Let $F$ be monic integral of degree $d\ge1$ with unit constant term, $H=\ln M(F)$, and $`S_N`$ the log number of distinct remainders of binary words of length $N$ modulo $F$. Include repeated factors. For each root $z$, with multiplicity, put

~~~math
                   L_z=\min(N,1/|\ln |z||),
~~~

using $`L_z=N`$ on the unit circle. Write $`L_1\ge\cdots\ge L_d`$ in decreasing order.

**Theorem.** There are absolute $h,c,C>0$ such that whenever $`0<H\le h`$,

~~~math
  \boxed{\displaystyle
      S_N\ge NH+c\min(d,N)+
             \sum_{i=1}^d\left(\ln L_i-C\ln(2i)\right)_+ .}          \tag{1}
~~~

For $`0<H\le\ln(49/48)`$ the same assertion holds with $-Cd$ in place of $c\min(d,N)$. In particular $m$ roots in the annulus $`|\ln |z||\le1/N`$ give the additional term $m\ln N-O(m\ln(2m))$ in (1), uniformly in the degree. The proof counts all radial scales together.

The earlier bounds for an irreducible polynomial cost [quadratic dependence on the number selected](../2026-12-21/the-neutral-contribution-to-the-scalar-length-series.md#the-neutral-contribution-to-the-scalar-length-series) or [an error of order the degree times its logarithm](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums). The change is to choose the extra rows **after** convolution with the triangular matrix used for rounding. On those coordinates, one needs bounds for normalized rows of a filtered recurrence. A Poisson integral gives a comparison on a shorter interval even when the original and filtered rows have very different norms.

## Two estimates for a recurrence

A recurrence of order $b$ will mean a linear combination of sequences $i^k\lambda^i$ with nonzero nodes $\lambda$ of assigned multiplicities, $k$ from zero through one less than the multiplicity and total multiplicity at most $b$. Only in the estimates below allow zero sequences as well.

Suppose $V\ge 8b$ is an integer and $`|\lambda|\le\exp(1/V)`$. For such a sequence $u$,

~~~math
 \begin{aligned}
      |u_{V-1}|^2 &\le \frac{C b^2}V\sum_{i\lt V}|u_i|^2,
      \\ \sum_{i\ge0}|u_i|^2\exp(-2A b i/V)&\le C\sum_{i\lt V}|u_i|^2
 \end{aligned}                                                         \tag{2}
~~~

with a sufficiently large absolute $A$. Sums starting at the beginning of a sequence start at zero.

For the elementary growth estimate put $a=\lfloor V/(2b)\rfloor$. On each progression of step $a$ starting at $`0\le l<a`$, the nodes become $\lambda^a$, of modulus at most $\mathrm e$. The generating series has denominator $`\prod_\lambda(1-\lambda^a Z)`$ with multiplicities, and numerator of degree below $b$. Indeed each sequence on this progression is a polynomial times a geometric sequence. The numerator coefficients are bounded by $(1+\mathrm e)^b$ times the largest absolute value on the first $b$ positions, by multiplication. At degree $j$ the reciprocal denominator has coefficient bounded by $\mathrm e^j\binom{b+j-1}{j}$. Hence for $k\ge b$,

~~~math
       |u_{l+ka}|\le C_0^k
                   \left(\sum_{i\lt b}|u_{l+ia}|^2\right)^{1/2}.
~~~

Since $ba/V\ge1/4$, summing proves the second assertion of (2). It also proves $`\sum_{i<3V}|u_i|^2\le\exp(Cb)\sum_{i<V}|u_i|^2`$, by the same progression decomposition.

For the first assertion take the full list of independent recurrence rows for these nodes, and let $`G_j`$ be the Gram matrix on the first $j$ sites. The first $b'$ sites have full rank, where $b'\le b$ is the actual total multiplicity, by confluent interpolation. Using the growth estimate at $\lfloor V/2\rfloor$ gives

~~~math
       \ln\det G_V-\ln\det G_{\lfloor V/2\rfloor}\ll b^2 .
~~~

The proof of the growth estimate works already for widths at least $4b$. At width $j>b'$ the largest possible fraction of squared norm at the last site equals $`1-\det G_{j-1}/\det G_j`$ by the determinant lemma. This fraction decreases weakly with $j$ since discarding the first site leaves a sequence in the same space. Its value at $V$ is therefore $O(b^2/V)$ by averaging. This proves (2).

## The comparison after convolution

Use the contracting roots $\lambda$ of $F$, with multiplicity, and put

~~~math
      f(Z)=\prod_{|\lambda|<1}\frac{1-Z/\lambda}{1-\bar\lambda Z}
                     =\sum_{i\ge0} f_i Z^i .
~~~

The coefficients are real, $`f_0=1`$ and $`|f|=\exp(H)`$ on the circle by the unit constant term. We use the [coefficient estimate (9)](../2026-12-21/the-neutral-contribution-to-the-scalar-length-series.md#rounding-and-measuring-the-joint-image) $`\sum_i |f_i|\ll d`$, valid with repetitions by the same proof using total argument increase.

Let $`M\ge L\ge C_1 d^6`$ be integers, with $`C_1`$ a sufficiently large absolute constant. Let $u$ be a two-sided recurrence of order at most $d$ with all $`|\ln|\lambda||\le1/L`$. Define

~~~math
    U(Z)=\sum_{j\ge0}u_j Z^j,\qquad
            W(Z)=f(Z)U(Z)=\sum_{j\ge0}w_j Z^j .
~~~

For each fixed constant $`C_2`$, increasing $`C_1`$ if needed, we claim

~~~math
     \boxed{\displaystyle
      \max_{0\le j\lt M}|w_j|
        +\max_{1\le j\le C_2 d}|u_{-j}|
         \ll \frac{d^3}{\sqrt L}
                     \left(\sum_{j\lt M}|w_j|^2\right)^{1/2}.}            \tag{3}
~~~

The second maximum can be omitted. The implied constant can depend on $`C_2`$. Normalize the sum on the right to one. If it is zero, $`f_0=1`$ and the recurrence give the claim directly.

The coefficients of $W$ obey a recurrence of order at most $2d$ with node moduli at most $\exp(1/L)$, by multiplying the rational expressions. Put $R=\exp(-2Ad/L)$ and $r=\exp(-B d^2/L)$ with a fixed large $B>4A$. By (2), $`\int|W(R\zeta)|^2\,dm(\zeta)\ll1`$ for normalized circle measure $m$.

Write $f=e^H I$ with $I$ a finite Blaschke product up to a constant of modulus one. Jensen's formula on each factor gives

~~~math
            \int -\ln|I(R\zeta)|\,dm(\zeta)
                =\sum_{|\lambda|<1}-\ln\max(R,|\lambda|)
                         \le d\ln(1/R).
~~~

The integrand is nonnegative. The Poisson kernel at $r/R$ has maximum $(R+r)/(R-r)\ll L/d^2$, so its convolution with this integrand is bounded absolutely. Apply the subharmonic inequality to $`\ln|U|`$ on the disk of radius $R$, and denote Poisson convolution at $r/R$ by $\mathcal P$. We get

~~~math
       |U(r\zeta)|^2
           \le C\exp\left(\mathcal P\ln |W(R\,\cdot)|^2(\zeta)\right)
           \le C\mathcal P\big(|W(R\,\cdot)|^2\big)(\zeta).
~~~

Logarithmic singularities at boundary zeros are integrable. Integration and Parseval show that for $l=\lfloor L/(B d^2)\rfloor$,

~~~math
                         \sum_{0\le j\lt l}|u_j|^2\ll1.                  \tag{4}
~~~

For $`0\le j<l/2`$ apply the first estimate of (2) in reverse on the interval from $j$ to $l-1$, using the reciprocal nodes. This gives $`|u_j|\ll d/\sqrt l`$. Extending backwards by at most $`C_2 d`$ sites preserves this estimate. In fact each extension by one site increases squared norm by a factor at most $(1-Cd^2/l)^{-1}$ by (2) on the extended interval. The product stays bounded by the lower bound on $L$. Thus the negative indices satisfy (3). For $`j<l/2`$ the convolution and $`\sum |f_i|\ll d`$ give $`|w_j|\ll d^2/\sqrt l`$. For $`l/2\le j<M`$ apply (2) to $w$ on a window ending at $j$ of length $\lfloor l/2\rfloor$. This proves (3).

## Rounding several scales in the same word

We first work at $`0<H\le\ln(49/48)`$. Take $N=M+b$ with $`0\le b\le C_2 d`$. Select a list of $m$ roots, conjugation invariant and using the initial multiplicities at each node. For each selected root use the integer scale

~~~math
                   l_i=\lfloor\min(M,L_i)\rfloor\ge C_1d^6 .
~~~

Here we have indexed the selected roots in order of decreasing scale. For the moment suppose $m>0$. On the first $M$ sites take the real space of evaluation rows at these roots, with derivatives up to the chosen multiplicities minus one, in conjugate pairs where necessary. They extend to all integer indices by the same recurrence. The rows are independent by interpolation.

Let $`C_f=(f_{i-j})_{i,j\ge0}`$ with negative subscripts giving zero. Multiply each truncated row on the right by $`C_f`$. Reversing the first $M$ coordinates of this product gives exactly the first $M$ coefficients of $W$ in (3), with $`u_j`$ the original row read at $M-1-j$. In particular this operation is injective on the truncated rows. Take a basis $U$ of the original rows for which the rows of $`U C_f`$ are orthonormal, respecting the increasing filtration by adjoining the scales in the indicated order. Use the full real space at each tied scale. Linear combinations at step $i$ use only nodes satisfying the bound for $`l_i`$. Thus (3) gives

~~~math
       \max_j |(U C_f)_{ij}|+
           \max_{M\le j\lt N}|U^{\rm ext}_{ij}|
                           \ll d^3/\sqrt{l_i}.                        \tag{5}
~~~

Here $U$ is zero-padded after $M$ sites for matrix products and $U^{\rm ext}$ denotes continuation by the underlying recurrences for the appended positions. The second maximum is omitted if $b=0$.

Let $T$ be multiplication by the indeterminate on the real space of the contracting roots of $F$, with Taylor coordinates for multiple roots and conjugate symmetry. Write $v$ for the image of one and $a$ for the dimension. Then $v$ is cyclic, $`|\det T|=e^{-H}`$ and $f(T)=0$. Set

~~~math
    P(w)=\sum_{j\ge0}w_jT^jv,\qquad
          Z=P([-1,1]^{\mathbb N_0}),\qquad
          K=(P,U)([-1,1]^{\mathbb N_0}).
~~~

These are compact images by absolute convergence. The slice at $P=0$ contains a box with half widths $`R_i=c_1\sqrt{l_i}/d^5`$. Indeed, for $`|t_i|\le R_i`$ take the input
$`w=C_f (U C_f)^{\mathsf T}t`$. Equation (5) bounds the sup norm before the last convolution by $`C c_1 m/d^2`$. The coefficient one-norm of $f$ is $O(d)$, so $w$ is in the cube for sufficiently small $`c_1`$. Now $P(w)=0$ by $f(T)=0$, and $Uw=t$ by orthonormality. Taking midpoints with any lift of each point of $Z$ gives

~~~math
                         |K|\ge 2^{-a}|Z|\prod_{i=1}^m R_i .          \tag{6}
~~~

Volumes are Euclidean in the chosen coordinates.

For a fixed large constant $`C_3`$ let $Q$ be diagonal with $`Q_i=C_3 d^4/\sqrt{l_i}`$. At any finite truncation of length at least $M$, form

~~~math
          \begin{pmatrix}
               C_f &0\\ Q^{-1} U C_f&I_m
          \end{pmatrix}.
~~~

Every column has squared norm below the diagonal at most

~~~math
     e^{2H}-1+O(m/(C_3^2d^2))\le\frac{211}{5000}-\frac1{128^2}.
~~~

Indeed Parseval gives the first term, (5) gives the other, and $e^{2H}-1\le97/2304$ leaves positive slack. Apply [triangular rounding (1)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md) to an input from the cube of radius $1/500$ with zeros in the extra rows. Passing to a diagonal subsequence gives signs $\sigma$ with

~~~math
                P(\sigma)=P(w),\qquad
                |(U(\sigma-w))_i|\le301 Q_i .                        \tag{7}
~~~

In detail, the sign difference in the first rows is $`C_f`$ times a sequence bounded by $300$. Its $P$ image is zero by absolute convergence. The last rows of the finite equations give the remaining inequalities since the absolute values of the extra signs equal one.

## The volume and the last positions

For each target in $K/500$, retain the first $M$ signs from (7) and append all words of $b$ signs. This gives exactly $`\exp(S_b)`$ distinct sign remainders for that target, with $`S_0=0`$. Indeed multiplication by the indeterminate is invertible modulo $F$ and equality of signs is equivalent to equality of the corresponding binary readings. Each full remainder determines the two readings by $P$ and $U^{\rm ext}$ on its $N$ coefficients, including all derivatives.

For each such remainder the target lies in a translate, determined by the remainder, of

~~~math
                 T^M(2Z)\ \times\ \prod_i[-C_4 Q_i,C_4 Q_i].
~~~

The original and appended tails give the two copies of $Z$. The sum on the appended positions in each extra row is $`O(bd^3/\sqrt{l_i})=O(Q_i)`$ by (5). Integrating the covering multiplicity and using (6) gives

~~~math
  e^{S_b}500^{-a-m}2^{-a}|Z|\prod_i R_i
      \le e^{S_N-MH}2^a|Z|\prod_i (2C_4 Q_i).
~~~

The same argument with no extra coordinates holds for $m=0$, without any lower bound on the scales. Taking logs gives

~~~math
           S_N\ge NH+S_b-bH-d\ln 2000+
                          \sum_{i=1}^m\ln\frac{l_i}{C_5 d^9}.         \tag{8}
~~~

Choose $b=0$ first. Keep all roots for which $`L_i>C_6 d^9`$ with $`C_6`$ sufficiently large so that (8) applies and the integer parts cost at most a factor two. This gives a penalty $d\ln 2000$ and the sum of $`(\ln(L_i/(C_6d^9)))_+`$, after increasing $`C_6`$.

For the stronger estimate choose $`b=C_2d`$ with $`C_2`$ a sufficiently large fixed integer. By [the gain for arbitrary recurrences (2)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#results), on decreasing $h$ sufficiently we have $`S_b-bH\ge(\ln 2000+2)d`$. When $N\ge2b$, use the same selection with larger constants, since $M\ge N/2$. For $`N<2b`$ the sum with cutoff $`C_6d^9`$ is zero and [the rank gain (1)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#results) gives $`S_N\ge NH+(\ln2-H)\min(d,N)`$.

Finally for $N\ge d$, replacing $`C_6d^9`$ by $(2i)^C$ costs at most

~~~math
      \sum_{i\le d}\big(\ln(C_6d^9)-C\ln(2i)\big)_+ .
~~~

This is at most $d$ for sufficiently large fixed $C$. In fact the part with $i\ge\sqrt d$ is zero for large $C$, and the other part is $O(\sqrt d\ln(2d))$ before increasing $C$ for the finitely many small degrees. For $`N<d`$ the sum in (1) is bounded by $N^{1/C}\ln N$, at most $(\ln2-h)N/2$ after the same adjustment. This proves (1) and its version at the larger height.

## An immediate restriction on small counts

Let $`D=S_N-NH`$ in the small-height range, and let $m$ count the roots with $`|\ln|z||\le 1/L`$ for some $`1<L\le N`$. Then

~~~math
       D\ge c\min(d,N)+m\big(\ln L-C\ln(2m)\big)_+
                         \qquad(m\ge1).                              \tag{9}
~~~

In particular at $N\ge d$, if $D$ is at most a fixed power of $\ln N$ then $m\ll D/\ln N$ for every fixed $L=N^\epsilon$, $`0<\epsilon\le1`$, with constants depending on these exponents. For $D=o(\ln N)$ every root stays outside that annulus. The estimates permit all roots to stay off the unit circle, and they do not give a positive absolute lower bound for $H$.

## Adding the degree term to the annulus sum

There is a stronger version for an irreducible $F$ as $H\to0$. Put $L=\ln(1/H)$, $`c_*=\tfrac12\,12^{-1/3}`$ and $`C_0=\tfrac32\ln(12^{1/3}/3)-25/12`$. Uniformly for $N\ge 2d^2$,

~~~math
 \boxed{\begin{aligned}
 S_N\ \ge\ &NH+c_* d H^{-1/3}
           \left(L+\tfrac32\ln L+C_0-o(1)\right)
 \\ &+\sum_{i=1}^d\big(\ln L_i-C\ln(2i)\big)_+ .
 \end{aligned}}                                                        \tag{10}
~~~

In particular the [second term in the fourth root bound (2)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) and the radial contribution can be kept **additively**.

Use $b=d^2$ appended signs. Here are the changes to the proof of (8). Extend (3) to negative indices through $-d^2$. In the backward extension after (4), the total norm factor is at most $\exp(O(d^4/l))=O(1)$ since $l\gg L'/d^2$ for the scale $`L'\ge C_1d^6`$ in (3). The reversed window estimate (2) works on the last $l$ sites of the reversed extension containing the new endpoint at each step. Thus (5) holds on all the appended positions. Increase $`Q_i`$ to $`C_3 d^5/\sqrt{l_i}`$ so their total contribution is still $`O(Q_i)`$, and the squared column bound only improves. This replaces $d^9$ in (8) by $d^{10}$. As before, $M=N-b\ge N/2$ and replacing the cutoff by $(2i)^C$ costs $O(d)$.

The [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $H^{-1}\ll(\ln d)^3$ and $d\to\infty$. Hence $bH/(dH^{-1/3}L)\to\infty$. The refined support estimate in that same result at $b$ bounds $`S_b-bH`$ from below by the second term of (10). The additional $O(d)$ loss is $o(dH^{-1/3})$, as required.
