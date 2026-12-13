# How much collision entropy must remain after the last injective prefix?

Let $n=\lfloor\log_2p\rfloor$ and $y\in\mathbb F_p^\times$ have order $>p^{1/3}$. Write $E_j$ for minus the logarithm of the probability that two fair binary words on the first $j$ powers of $y$ have equal sums. Write $b$ for the longest injective binary prefix through $n$, so that the first signed relation has width $b+1$ when $b<n$. Put

$$
 E=E_n,\qquad R=E-b\ln2,\qquad L=\ln(n/E).
$$

Along every sequence with $E=o(n)$, the following lower bound holds for the **remaining** entropy. All logarithms except the one defining $n$ are natural.

$$
 R\ \ge\ (\ln 2-o(1))\,\frac{b\ln(n/b)}{\ln b}
       + c n\left(\frac{\ln\ln n}{\ln n}\right)^3 .                    \tag{1}
$$

For instance, at $b\sim n/\ln n$ the first term is asymptotic to $(\ln2)n\ln\ln n/(\ln n)^2$. The unconditional Dobrowolski term alone is smaller at this scale. The same lower bound applies to $\ln|S_n(y)|-b\ln2$, since log support dominates collision entropy. The change from bounding total entropy to bounding $R$ also gives a longer interval of exact modular relations near the injective-prefix bound. [Previous bounds in terms of the shortest relation](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md)

## The degree and Mahler measure paid by the remaining sites

There is a monic integral unit polynomial $D$ vanishing at $y$ modulo $p$, of degree $d$ and logarithmic Mahler measure $H$, such that, with $w=\max(b,d)$,

$$
 nH+\frac d2\ln(n/w)\le(1+o(1))R.                                     \tag{2}
$$

In particular $d\le (2+o(1))R/L$ and $H\le(1+o(1))R/n$. The relative error here is measured against $R$ even if $R=o(E)$.

Use the degree-sensitive transfer polynomial, for which $H\ll E/n$ and $d\ll E/\ln(n/E)$. Its construction works at the stated order: the requirement on order in the proof excludes a marked cyclotomic factor via $\deg\Phi_a\ge\sqrt{\operatorname{ord}_p(y)/2}>d$; the projected lattice construction itself applies to $T-y$. The source uses a ceiling for the width. Applying it at $\lceil\log_2p\rceil$ changes the terminal entropy by at most $\ln2$ and leaves all comparisons through our $n$ available. We have $b\to\infty$ by the shortest-relation estimate, $b\le E/\ln2$ and $w\le C E=o(n)$. [Degree-sensitive modular transfer](../../solved-conjectures/research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md#paying-for-the-degree-of-the-selected-polynomial)

Set $U=E_n-E_w\le R$. The rank increment for $w\ge d$ gives $U\ge (d/2)\ln(n/w)-Cd$. Thus $d=o(R)$ and $R\to\infty$. The Mahler increment gives $U\ge(n-w)(H-CH^3)-Cd$, so $nH=O(R)$. Now use the simultaneous increment bound

$$
 U\ge (n-w)H+\frac d2\ln(n/w)
       -C\big[nH^3+d+d\ln(1+nH/d)\big].
$$

The error is $o(R)$ because $H=o(1)$, $d=o(R)$ and $nH=O(R)$. Also $wH=o(R)$. This proves (2). The elementary degree bound follows from $\ln(n/w)\ge L-O(1)$. [Rank and Mahler increments, equations (1) and (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-collision-entropy-a-longer-binary-word-gains-over-its-prefix.md#the-rank-and-mahler-contributions-at-the-same-prime)

## What the injective prefix forces in characteristic zero

Choose a monic irreducible factor $P$ of $D$ marked at $y$, and let $\alpha$ be a root, $d_0=\deg P$ and $H_0=\ln M(P)$. Every equality at $\alpha$ survives reduction at $y$. Thus the $2^b$ binary sums at $\alpha$ are distinct. In particular,

$$
 d\ge d_0\ge (2\ln2-o(1))\,b/\ln b.                                    \tag{3}
$$

Indeed for one conjugate $z$ the centered fair sum has, in each real or imaginary coordinate, a subgaussian tail at scale $\sqrt b\max(1,|z|^b)$ by the bounded-differences inequality. A union bound puts at least half the words simultaneously in a translated Minkowski box with these coordinate radii multiplied by $C\sqrt{\ln(2d_0)}$. Partition each interval into cells of length $1/3$. Two distinct order elements in the same cell would have difference of absolute norm strictly between zero and one. Since all the chosen radii are at least one, this gives

$$
 (b-1)\ln2\le bH_0+\tfrac12 d_0\,[\ln b+\ln\ln(2d_0)+O(1)].
$$

Here $H_0\le H=o(1)$. If $d_0\le b$ this gives (3), and $d_0>b$ already suffices. When $d\le b$, inserting (3) in (2) gives the first term of (1). When $d>b$, $d\ln(n/d)\ge b\ln(n/b)$ by monotonicity below $n/e$, which is stronger. Dobrowolski's bound $H\ge H_0\gg(\ln\ln n/\ln n)^3$ supplies the second term in both cases. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

If $R=o(b)$, the marked power order must also have small root discriminant relative to its degree. In fact

$$
 |\operatorname{disc}P|^{1/d_0}
 \le d_0\exp\!\left[-(\ln2-o(1))\,\frac{bL}{R}\right].                \tag{5}
$$

Put $\Delta=d_0\ln d_0-\ln|\operatorname{disc}P|$. Here $d_0\le d=o(b)$ by (2). The native prefix estimate at $b$ gives $b\ln2\le b H_0+\Delta/2+(d_0/2)\ln(1+b/d_0)+O(d_0+d_0H_0)$. All terms except $\Delta/2$ are $o(b)$. Thus $\Delta\ge(2\ln2-o(1))b$, and $d_0\le(2+o(1))R/L$ gives (5). This uses the discriminant of the displayed polynomial, i.e. of $\mathbb Z[\alpha]$. [Collision entropy of a prefix and its discriminant deficit](what-near-invariance-of-one-binary-collision-forces-on-the-native-discriminant.md#prefix-collision-and-discriminant-deficit)

## Which modular relations must lift?

For any fixed $0<\varepsilon<\ln2$, **every** nonzero $F\in\mathbb Z[T]$ obeying

$$
 \max\left\{\frac{\deg F}{n},\frac{2\ln\|F\|_1}{L}\right\}
          \le \frac{(\ln2-\varepsilon)n}{R}                              \tag{4}
$$

vanishes at $y$ modulo $p$ if and only if $P\mid F$ over $\mathbb Q$. Here $\|F\|_1$ denotes the sum of absolute coefficients. In fact any nonzero $F(\alpha)$ has nonzero integer norm at most $\exp[(\deg F)H_0+d_0\ln\|F\|_1]$. By (2), the exponent in this bound is at most $(1+o(1))R$ times the maximum in (4), since $\ln(n/w)\ge L-O(1)$ and $L\to\infty$. It is strictly less than $\ln p$. A modular zero would make this norm divisible by $p$.

Consequently if $R\ln n=o(nL)$, the entire binary partition lifts simultaneously through width $\lfloor(\ln2-\varepsilon)n^2/R\rfloor$. Indeed the coefficient norm of a signed word of that width is polynomial in $n$, because $R\to\infty$. Even without this rate assumption every fixed-arity shortest relation lifts to $P$, and the first native relation then has the same width as the first modular one. If some shortest relation has at most $K$ terms for fixed $K$, the native first-width discriminant estimate gives $H_0\gg_K1/\ln(2d_0)$, with $d_0\le b$ by divisibility. Hence in this case $(2)$ gives the stronger additive bound $R\gg_K n/\ln(2b)$. If its larger extreme gap is $a$, the native quadratic end-spacing bound gives $a\ll_K H_0^2 b$, hence also $R\gg_K n\sqrt{a/b}$. [Discriminant estimate for shortest relations](how-many-shortest-signed-returns-of-fixed-arity-can-carry-a-small-factor.md#a-discriminant-obstruction-at-the-first-width) · [Quadratic extreme gap](a-mahler-gap-from-the-end-spacing-of-a-binary-return.md)

For example, if $b\sim n/\ln n$ and a fixed-arity shortest relation exists, the last estimate on $\ln(2b)$ already makes $R\gg_K b$. Thus the first injective prefix cannot account for $(1-o(1))E$ in that regime. For general shortest relations (1) still permits $E=o(n)$.
