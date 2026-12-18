# How much one more reading can reveal at every prime

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. Write
~~~math
  \mathfrak m=(p,T-z)\subset\mathbb Z[T],\qquad
  a=-\frac1n\ln\max_y\Pr\left(\sum_{i=0}^{n-1} B_i x^i=y\right)
~~~
for any integer lift $z$ of $x$ and independent fair bits $B_i$. The ideal $\mathfrak m$ is the kernel of evaluation at $x$ modulo $p$, independent of the lift.

**One split suffices.** Choose *any* ideal $I$ of $\mathbb Z[T]$. Group the polynomials of degree below $n$ with binary coefficients according to their residue modulo $I$. In one nonempty group count the number $L$ of different residues modulo $\mathfrak m I$. At every eligible pair,
~~~math
             \boxed{\displaystyle
                   \frac{\ln L}{n}\le C\sqrt{a\ln(2/a)} .}             \tag{1}
~~~
The estimate holds for every group, independently of the size or the choice of $I$. The constant is absolute.

Thus uniform exponential growth of the ordinary subset sums is equivalent to finding, at each sufficiently large eligible pair, **one group with at least $\exp(\eta n)$ different readings modulo $\mathfrak m I$**, for some absolute $\eta>0$. For necessity take $I=\mathbb Z[T]$. For sufficiency (1) gives $a\gg\eta^2/\ln(2/\eta)$ by monotonicity on $0<a\le\ln 2$. Ordinary support size is at least $\exp(an)$.

Here are three choices of what to reveal.

* Group by the first $b$ Hasse derivatives, the coefficients of $U(x+v)\bmod v^b$ over $\mathbb F_p$. Count the possible next coefficients. This uses $I=(p,(T-z)^b)$, since $\mathfrak m I\subseteq(p,(T-z)^{b+1})$.
* Fix **any** lift $z$, group by $U(z)\bmod p^b$, then read $U(z)\bmod p^{b+1}$. Take $I=(p^b,T-z)$, for which $\mathfrak m I\subseteq(p^{b+1},T-z)$.
* Group by $U\bmod\mathfrak m^b$. This fixes the coefficient of $v^j$ in $U(z+v)$ modulo $p^{b-j}$ for each $0\le j<b$. Reveal **an extra digit of every one of these coefficients together**, as well as the coefficient of $v^b$ modulo $p$. The bound applies to the number of distinct joint outcomes, even though there are $p^{b+1}$ elements of $\mathfrak m^b/\mathfrak m^{b+1}$.

In all three examples $b\ge0$ is arbitrary. The ideals allow cancellation of $T$ since $T$ is a unit modulo each proper ideal displayed. For the last example use the expansion in $T-z$, in which $\mathfrak m^b$ consists exactly of the polynomials satisfying the indicated zero congruences. This also proves the size of the quotient. The first two observations are coarser than the full refinement modulo $\mathfrak m I$. In particular (1) applies to each one at any depth, even if the previous observations already have exponential support.

## A bound for one polynomial multiplication

Let $N\ge n$, let $B\ge1$ be an integer and allow digits $0,\ldots,B$ through width $N$. Suppose $a\le g$ with $g$ sufficiently small, and set $u=\ln(B/g)$. Let $Q$ be the monic polynomial from [the auxiliary multiple construction](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md#finding-the-auxiliary-multiple-from-the-ordinary-words), so
~~~math
      Q\in\mathfrak m,\quad Q(0)=\pm1,\qquad
      D+\ln T_Q(2N)\le C_0gN,\qquad D=\deg Q .                           \tag{2}
~~~
Here $T_A(v)$ denotes the Euclidean covolume of the first $v$ shifts of $A$. We show that in any one residue class modulo $I$, the number $L_Q$ of residues modulo $QI$ satisfies
~~~math
  \begin{aligned}
                \ln L_Q&\ll N(\sqrt{gu}+gu),
                \\ \ln L_Q&\ll Ng(b+u) \qquad\text{if }Q^b\in I .
  \end{aligned}                                                         \tag{3}
~~~
The proof uses just (2), so works for any such $Q$ with constants depending on $C_0$. Since $QI\subseteq\mathfrak m I$, taking $B=1$, $N=n$ and $g=a$ sufficiently small proves (1). For $a$ bounded below use $L\le 2^n$. In the three examples above $Q^b\in I$, giving both bounds in (3). With binary digits their minimum is $`O(N\min\{\sqrt{g\ln(1/g)},g(b+\ln(1/g))\})`$.

### Cancelling the shift

We may assume $TA\in I\Rightarrow A\in I$. Indeed put $`I'=\{A:T^kA\in I\text{ for some }k\ge0\}`$. This ideal allows cancellation, and any one group modulo $I$ lies inside a group modulo $I'$. We have $I\cap QI'=QI$. For if $Y\in I\cap QI'$, then $T^kY\in QI$ for some $k$. As $Q(0)=\pm1$, write $1=UT^k+VQ$ over $\mathbb Z[T]$ and multiply by $Y$ to obtain $Y\in QI$. The number of distinct readings in the original group is therefore bounded by the count for the enlarged group. If $Q^b\in I$, we still have $Q^b\in I'$.

### Selecting the span

Write $V_w=\mathbb Z[T]_{\lt w}$ and $\Lambda(w)=I\cap V_w$. In $\Lambda(w)$ minimize
~~~math
        c_w(M)=(w-h(M))u+\ln\det M,\qquad C(w)=\min_M c_w(M)
~~~
over sublattices, choosing a greatest-rank minimizer $M$. Here $h$ denotes rank and $\det$ means Euclidean covolume in the span, including $\det 0=1$. Existence follows from integer Gram determinants. The minimizer is primitive **inside $\Lambda(w)$** by the determinant term.

For some $N\le w\le2N$, either $M=0$ or
~~~math
             M=\Lambda(w)\cap F V_h,\quad h=h(M),\quad \deg F=w-h       \tag{4}
~~~
for a primitive integer polynomial $F$ with $F(0)\ne0$. We recall why the [two-padding argument](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) holds for this ideal. Every rank-$`j`$ orthogonal quotient of a minimizer has covolume at most $e^{ju}$ by comparison with the sublattice removed. Every nonzero rank-$`j`$ sublattice of the projection of $\Lambda(w)$ off the greatest-rank minimizer has covolume strictly larger than $e^{ju}$ by lifting. Thus an isometric copy of a minimizing lattice inside another such kernel at the same threshold lies in that kernel's greatest-rank minimizer. Otherwise projecting the copy would contract a quotient of too small a covolume.

Both zero paddings work since $I$ is an ideal. A nonzero minimizing span uses both ends, since otherwise dividing by $T$ or multiplying by $T$ would embed it back into itself with a shifted endpoint. Here division uses the hypothesis on $I$. Starting with a nonzero span at $N$, the two paddings increase rank by at least one at each step, so codimension cannot increase. It starts below $N$, hence stays equal on some step by width $2N$. At the smaller width the span together with its shift has dimension $h+1$, so the [consecutive shift lemma](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts) gives the rational span of $F V_h$. Its integer points are $F V_h$ by Gauss's lemma. Primitivity in $\Lambda(w)$ gives (4). If the minimizer at $N$ vanishes use $w=N$.

### Comparing the two lattices

If $h>D$ put $v=h-D$ and take
~~~math
                    R=Q(M\cap F V_v)\subseteq QI\cap V_w .
~~~
This has rank $v$ and
~~~math
             [FQ V_v:R]=[F V_v:M\cap F V_v]\le [F V_h:M].
~~~
The last inequality follows by inclusion on cosets. Consequently, writing $E=c_w(R)-C(w)$, for every integer $m\ge2$ we have
~~~math
 \begin{aligned}
       0\le E&\le Du+\ln T_{FQ}(v)-\ln T_F(h)
              \\ &\ll guN+C(w)/m+mgN.
 \end{aligned} \tag{5}
~~~
Indeed apply [the determinant estimate (6)](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md#a-determinant-estimate-independent-of-the-power-removed) using (2) and
$\deg F+\ln T_F(h)\le C(w)$. If $h\le D$, take $R=0$, giving $0\le E\le Du$ directly.

By comparison with zero, $C(w)\le 2Nu$. Use $m=\lceil\sqrt{u/g}\rceil$ in (5). If $Q^b\in I$ we can also use $C(w)\ll Ng(b^2+bu)$ by testing shifts of $Q^b$ with the same finite Toeplitz power bound as in the cited estimate, or zero when $bD\ge w$. Then take $m=\lceil b+u\rceil+1$. This gives the respective bounds of (3) for $E$.

### Paying for the index exactly once

Write $`R^*=\Lambda(w)\cap\mathop{\mathrm{span}}_{\mathbb R}R`$, $`j=[R^*:R]`$. The cost excess for $`R^*`$ is $E-\ln j\ge0$. Project $\Lambda(w)$ orthogonally off $R$ to obtain $\Gamma$. Every sublattice $J$ of $\Gamma$ satisfies
~~~math
                    \ln\det J\ge u h(J)-(E-\ln j)
~~~
by lifting it with kernel $`R^*`$ and comparing to $C(w)$. The [Gaussian count (7)](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md#counting-points-in-the-projection) therefore gives
~~~math
          \ln\#\{y\in\Gamma:\|y\|\le B\sqrt N\}
                       \le E-\ln j+O(Ng^2\ln(1/g)).
~~~
Indeed after scaling by $e^{-u}$ the radius is $g\sqrt N$ and $\Gamma$ has rank at most $2N$.

Subtract a fixed representative word from each word of our group and pad with zeros. These differences lie in $\Lambda(w)$ in the indicated ball. Within each projected point all differences agree modulo $`R^*`$, so there are at most $j$ classes modulo $R$, hence at most $j$ modulo $QI$. This cancels the entire $-\ln j$ in the count. The error is absorbed by either estimate in (3), proving the claim. No saturation of the modular relation lattice in $\mathbb Z^w$ was assumed.

## When all choices give the same maximum as derivatives

Color a pair of distinct binary words by the multiplicity of $x$ as a root of their difference modulo $p$, including color zero. Let $K$ be the maximum size of a family in which all pairs have the same color. Then $K$ is the largest split by one extra Hasse derivative. Indeed, if the common color is $b$, the words agree up to order $b-1$ and disagree pairwise at order $b$. Conversely pick a representative for each next coefficient at any one such split. In particular $K\le\max L$, and (1) shows that a lower bound $K\ge\exp(\eta n)$ for every eligible pair suffices. It is also necessary since color zero gives the original support size by choosing representatives.

Suppose a monic irreducible polynomial $P$ vanishes simply at $x$ modulo $p$ and
~~~math
            \mathop{\mathrm{ord}}_{T=x}\overline Z
                         =\mathop{\mathrm{ord}}_P Z                         \tag{6}
~~~
for every nonzero difference of binary words. This holds [simultaneously at slow multipliers](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md) outside $\exp(o(n))$ primes when the cutoff for $a$ tends to zero. At any such pair we have the exact identity
~~~math
                      \max_{I,\text{ group}} L=K .                     \tag{7}
~~~

For the proof, in a nonsingleton group choose a difference $Z=P^b A$ of least color $b$, so $A(x)\ne0\bmod p$. Any other nonzero difference $Y$ in that group has the form $P^b C$. In $I/\mathfrak m I$, an $\mathbb F_p$-vector space, the identity $AY=CZ$ gives
~~~math
                      A(x)[Y]=C(x)[Z].
~~~
Thus either the split is constant or $[Y]=0$ exactly for differences of color greater than $b$. In the second case representatives of different readings form a family of common color $b$. This proves (7). It also shows that the maximum can be obtained with an ideal $(P^b)$, since two words agreeing modulo $P^b$ differ by an element of $\mathfrak m(P^b)$ precisely when their next coefficients agree, by (6).

## Saturation at every depth and a divisibility test

There is an additional consequence of (5) that does not use Gaussian counting. For some absolute $c>0$, suppose $a$ is sufficiently small. For **every** ideal $I$ containing some power of $\mathfrak m$, for every width up to $2n$, and every threshold
~~~math
                              1\le u\le c/a ,
~~~
the greatest-rank minimizing lattice is saturated in the full integer lattice. The exponent of $\mathfrak m$ is unrestricted. Such an ideal automatically allows cancellation of $T$.

To see this, take $N=2n$ and $g=a$ in (2). Equations (4) and (5) work for every real $u\ge1$. Set $m=\lceil\sqrt{u/a}\rceil$. At the selected width $w\in[2n,4n]$, if $M\ne0$, let $U$ be the image of $F V_h$ modulo $I$. It is a finite abelian $p$-group of order $[F V_h:M]$, since $I$ contains a power of $\mathfrak m$. The image $U'$ of $FQ V_v$ lies in $U$, with $v=\max(0,h-D)$. If $U\ne0$, then $U'$ is strictly smaller. Indeed $`U'=Q\,\mathop{\mathrm{im}}(F V_v)`$ and $`\mathop{\mathrm{im}}(F V_v)\subseteq U`$. Equality $U'=U$ would first force $`\mathop{\mathrm{im}}(F V_v)=U`$ by cardinality, then $QU=U$, impossible because $Q$ acts nilpotently modulo $I$.

In (5) compare $M$ to $\Lambda(w)\cap FQ V_v$ instead of $R$. The index term in the first line is now exactly $\ln|U'|-\ln|U|$. When $h\le D$ the analogous inequality is $0\le hu-\ln T_F(h)-\ln|U|$. Hence for $U\ne0$,
~~~math
                 \ln p\le\ln(|U|/|U'|)
                    \le C N(\sqrt{au}+au)<\ln p
~~~
by choosing $c$ small. Therefore $M=F V_h$ is saturated. The zero minimizer is already saturated. At any earlier width the padded minimizer lies inside this one. Every integer point of its span thus belongs to the kernel at the earlier width and is in that minimizer by primitivity there.

**Divisibility test.** For any two nonzero integer polynomials $A,B$ of degrees below $n$ and Euclidean coefficient norms at most $\exp(c/a)$, take their primitive rational gcd $G$ with positive leading coefficient. Then
~~~math
               (A/G)(x)\ne0 \pmod p\quad\text{or}\quad
               (B/G)(x)\ne0 \pmod p.                                   \tag{8}
~~~
In particular, after ignoring all irreducible factors that do not vanish at $x$, the factorizations of **all** these polynomials are totally ordered by divisibility, including multiplicities. Indeed, if $A_0=A/G$ does not vanish, every retained factor of $A$ occurs in $G$, which divides $B$, and conversely if $B/G$ does not vanish.

Indeed write $A=GA_0$, $B=GB_0$. If both cofactors vanish at $x$, use the ideal
~~~math
                    I=\mathfrak m^{r+1}
~~~
where $r$ is the largest integer with $G\in\mathfrak m^r$. It is finite by the expansion in $T-z$. This ideal contains $A,B$ and excludes $G$. At width $2n$ and threshold $c/a$, the minimizer contains all shifts of $A,B$ fitting in that width. Any kernel vector of length at most $e^u$ belongs to the minimizing span by the strict quotient inequality, then to the lattice by primitivity. Bézout over $\mathbb Q[T]$ expresses $G$ as a rational combination of those shifts, since the coprime cofactors have degrees below $n$ and admit multipliers of degrees below $n$. Saturation would give $G\in I$, a contradiction.

The cutoff in (8) depends only on $a$. It does not automatically cover every signed difference of length $n$, whose norm may reach $\sqrt n$. Neither (8) nor the splitting estimates prove an absolute positive lower bound on $a$.
