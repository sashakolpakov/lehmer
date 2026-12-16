# How many small-height readings fit in a short orbit of powers?

Let $p$ be prime, $x,b\in\mathbb F_p^\times$, $r=\operatorname{ord}_p(x)$ and $W\ge1$ an integer. Fix an integer $D\ge1$ and a real $H\ge0$. Count positions $0\le i<W$ such that $bx^i$ is the reduction of a nonzero algebraic number of degree at most $D$ and absolute logarithmic Weil height at most $H$. A reduction means that the number is a unit at a chosen place above $p$ and its residue equals the prescribed element of $\mathbb F_p$ in the residue field. The number and place may vary at each site. Each position counts once, even if it has several lifts. Repetitions of a residue at different positions are permitted.

If $M$ sites have such readings, then for every sufficiently large prime

~~~math
       M\ll_D 1+ H+\frac{HW}{\log p}+\frac Wr .                       \tag{1}
~~~

In particular, with $n=\lceil\log_2p\rceil$, $W\le Cn$ and $r\ge\kappa n$ for fixed $C,\kappa>0$, the count is $O_{D,C,\kappa}(1+H)$ independently of $n$. The order term accounts for repeated visits even when $H=0$.

The same estimate gives a positive exponential rate for the original fair binary word when the readings occur on a sparse set of sites. Put $T_D=\max\{t:\varphi(t)\le D^2\}$. Suppose $\log p\ge4D^4\log2$ and

~~~math
       M>1+T_D W/r,\qquad M\ge2+16D^4 HW/\log p.                     \tag{2}
~~~

Then there is an integer $1\le s\le W/(M-1)$ such that $x^s$ is the reduction of a nontorsion algebraic number $w$ of degree at most $D^2$ with $h(w)\le4H/M$. Write $E_n$ for minus the logarithm of the largest probability of any value of $\sum_{i=0}^{n-1}\xi_i x^i$, with independent fair bits $\xi_i$. Set $z=E_n/n$. For every sufficiently large prime satisfying (2),

~~~math
       z\gg_D \min\left\{1,\frac{n(M-1)}W,
                  \frac{\log(2+H/M)}{1+H/M}\right\}.                  \tag{3}
~~~

For example, $W=o(n)$, $r\ge\kappa n$, $M\to\infty$ and $H=O(M)$ imply $E_n\gg n$. The ratio $M/n$ may tend to zero. Since the support of a probability law has size at least the reciprocal of its largest atom, this gives exponentially many ordinary subset sums on the original $n$ sites.

There is a version stated entirely in the prime field. For an integer $U\ge1$, form the set $\mathcal R_U=\{a c^{-1}\bmod p:1\le|a|\le U,\ 1\le c\le U,\ p\nmid ac\}$. For $M=\#\{0\le i<W: bx^i\in\mathcal R_U\}$, the bounds above use $D=1$, $T_D=2$ and $H=\log U$. Indeed a rational number in lowest terms has absolute logarithmic height equal to the logarithm of the larger absolute numerator or denominator.

The earlier argument compared successive ratios in blocks and obtained a positive rate when a fixed fraction $\delta$ of the $n$ sites had readings of height $O_D(\delta^2\log p)$. Taking the least selected gap also controls the number of sites in each block. This yields (1), the height bound in (2), and the moving-density conclusion (3). [Earlier block comparison](when-many-powers-have-algebraic-representatives-of-small-height.md#joining-the-local-ratios)

## Spacing inside a block

For $M\ge2$, take any one lift $a_i$ at each of the $M$ selected positions. Embed their fields in $\overline{\mathbb Q}_p$ using the given places. We may regard the $a_i$ as algebraic numbers in one algebraic closure with a common reduction. Let $s$ be the **minimum positive difference of two selected positions**, achieved at $u,u+s$, and set $w=a_{u+s}/a_u$. Then $h(w)\le2H$, $[\mathbb Q(w):\mathbb Q]\le D^2$, and $w$ reduces to $x^s$. Also $(M-1)s\le W-1$. If $w$ is a root of unity of order $t$, then $t\le T_D$ and $r\mid st$, yielding $M\le1+T_D W/r$. This proves the required estimate in that case and excludes it under (2).

Write $B=D^4$. For any selected pair $i<j$, the nonzero number
$y=(a_j/a_i)^s w^{-(j-i)}$ has degree at most $B$ and reduces to one. If $y\ne1$, the product formula gives $\log p\le B h(y-1)$. Indeed the numerator ideal of $y-1$ contains a prime factor of norm at least $p$, and its logarithmic norm is at most the field degree times $h(1/(y-1))$. Therefore

~~~math
 y\ne1\quad\Longrightarrow\quad
 \frac{\log p}{B}\le \log2+2sH+(j-i)h(w).                             \tag{4}
~~~

If all readings lie in a common number field of degree at most $D$ with one common place, $B=D$ works in (4), and $D$ may replace $D^4$ in the second condition of (2).

If $2sH\ge (\log p)/(4B)$ then $M\le1+8BHW/\log p$ by the minimum spacing. Otherwise set $L=(\log p)/B-\log2-2sH\ge(\log p)/(2B)$. The nontorsion condition gives $h(w)>0$. Separate the selected indices into consecutive blocks at every gap of length at least $L/h(w)$. There are at most $1+Wh(w)/L$ blocks. Every consecutive pair $i,j$ in a block satisfies $(a_j/a_i)^s=w^{j-i}$ by (4). Multiplication gives the same equality for its two endpoints. Thus the span of the block is at most $2sH/h(w)$. Since its consecutive gaps are all at least $s$, it has at most $1+2H/h(w)$ sites. It follows that

~~~math
 M\le \left(1+\frac{W h(w)}L\right)
          \left(1+\frac{2H}{h(w)}\right)
   \le 1+\frac{2H}{h(w)}+\frac{8BHW}{\log p}.                        \tag{5}
~~~

At degree at most $D^2$ nontorsion numbers have $h(w)\ge c_D>0$, by Northcott finiteness and Kronecker's theorem. This proves (1). The two inequalities in (2) exclude the torsion case and the large-gap case. Subtracting $1+8BHW/\log p$ in (5) gives $h(w)\le4H/M$.

## Binary probabilities from the selected ratio

Here is the needed comparison for a single power. Suppose $x^s$ is the reduction of a nontorsion algebraic number $w$ of degree at most $D^2$, with $s\ge1$. At every sufficiently large prime, uniformly in $s,w,x$,

~~~math
       z\gg_D \min\left\{1,\frac ns,
                   \frac{\log(2+h(w))}{1+h(w)}\right\}.               \tag{6}
~~~

For small $z$ the observed-atom inverse gives a monic irreducible unit polynomial $P$ vanishing at $x$ modulo $p$, of degree $d_P\ll nz/\log(2+1/z)$ and logarithmic Mahler measure $J_P\ll z$. This works at every order and allows $P$ to be cyclotomic. Let $R$ be the primitive integer minimal polynomial of $w$ with positive leading coefficient. Write $d_w=\deg R$. The sum of its absolute coefficients is at most $2^{d_w}\exp(d_w h(w))$, including when $w$ is not integral. [Observed-atom inverse bounds, (3)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Every complex root $\beta$ of $R(T^s)$ has $\beta^s=w'$ for a conjugate $w'$ of $w$. Take $F=\mathbb Q(w')$ and $A=F\mathbb Q^{\rm ab}$. The Galois group of $A(\beta)/A$ acts by multiplying $\beta$ by roots of unity. Its order $l$ is at most $[\mathbb Q(\beta):\mathbb Q]$, and $\beta^l\in A$ since that group is cyclic. The finite field extension $F(\beta^l)/F$ is abelian, as $A/F$ is abelian. The uniform Amoroso–Zannier height lower bound gives $h(\beta^l)\ge c'_D>0$, since $[F:\mathbb Q]\le D^2$ and $\beta^l$ is nontorsion. Thus $[\mathbb Q(\beta):\mathbb Q]h(\beta)\ge c'_D$. The threshold depends only on $D$, even when the height of the target varies. [Amoroso and Zannier, Theorem 1.2](https://iris.unito.it/retrieve/handle/2318/1944877/1212225/AbelianoLMS2.pdf#page=2) · [Power-substitution degree and height argument](the-proper-subfields-of-a-reciprocal-graeffe-winner.md#a-finite-list-up-to-power-substitution-and-one-marked-polynomial-of-linear-degree)

Consequently $P\nmid R(T^s)$ for sufficiently small $z$ in terms of $D$. Their common modular root makes their nonzero integer resultant divisible by $p$. Bounding its factors at the roots of $P$ gives

~~~math
 \log p\le d_P d_w(h(w)+\log2)+s d_w J_P .
~~~

Since $n\asymp\log p$ and $d_w\le D^2$, either $sz/n\gg_D1$ or $(1+h(w))z/\log(2+1/z)\gg_D1$. The latter implies $z\gg_D\log(2+h(w))/(1+h(w))$, as is seen by considering $z\le(1+h(w))^{-1/2}$ and its complement. This proves (6). Substitution of $s\le W/(M-1)$ and $h(w)\le4H/M$ proves (3).

One can state the resulting restriction on slow words without hypotheses on $M$. For $0<z\le 1/4$, the same argument gives

~~~math
 M\ll_D 1+\frac Wr+\frac{HW}{\log p}
              +\frac{Wz}{n}+\frac{Hz}{\log(2+1/z)}.                   \tag{7}
~~~

If (2) fails the first three terms suffice. Otherwise the two alternatives in the resultant estimate give the last two terms using the bounds on $s$ and $h(w)$. When $z$ is bounded away from zero in terms of $D$, (1) implies (7).

In particular take $r\ge\kappa n$, $W=o(n)$, and any $M\to\infty$ selected positions. Along a sequence with $z\to0$, any degree-$\le D$ lifts of those translated powers satisfy
$M^{-2}\sum_i h(a_i)\to\infty$.
Otherwise at least half the lifts along a subsequence would have height $O(M)$, and (3) on that half would give $z\gg1$. Via the block and adjacent-phase bounds, a uniform positive $z$ also gives exponential decay of the near-maximal frequency proportion at the original $\lfloor\log_2 n\rfloor$ positions. [Transfer from the largest atom to the short frequency count](the-proper-subfields-of-a-reciprocal-graeffe-winner.md#a-bound-on-each-binary-atom-and-on-the-short-exponential-sum)

## A growing sparse collection

Take primes $p\equiv 2\pmod 3$ tending to infinity. Put $s=3^{\lfloor (\log_3 n)/2\rfloor}$ and let $x$ be the unique $s$th root of $2$ in $\mathbb F_p^\times$, which exists since $\gcd(s,p-1)=1$. One has $r\ge\operatorname{ord}_p(2)\ge n$, by $p\mid 2^{\operatorname{ord}_p(2)}-1$. Set $W=\lfloor n/32\rfloor$. Choose the $M=1+\lfloor(W-1)/s\rfloor$ positions $0,s,\ldots,(M-1)s$, and $b=2^{-\lfloor M/2\rfloor}\bmod p$. The readings lift to the rationals $2^{j-\lfloor M/2\rfloor}$, $0\le j<M$, of height at most $H=\lceil M/2\rceil\log2$.

Here $D=1$, $M\asymp\sqrt n$, $W/r\le1/32$, and $16HW/\log p=(1/4+o(1))M$. Thus (2) holds and (3) gives $E_n\gg n$. In this example $M^2/n$ is bounded while $H\to\infty$. It also gives $M\asymp H$ in (1).
