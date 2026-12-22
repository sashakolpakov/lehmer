# Which factors can change the doubling loss?

## Keeping the polynomial fixed

Use the [single prime experiment](a-summable-comparison-on-a-single-prime-cycle.md#two-integer-minima-and-a-doubled-word) with $n=2^j$. Take any minimizing prime and multiplier $p,x$ at $n$, and keep them for the doubled word. Write

~~~math
     v=(\ln2)/2,\qquad C_m(x)=\tfrac12\ln A_m(x,2),
     \qquad t=b_j=C_n(x)/n,\qquad a_j=1-C_{2n}(x)/(2nt).
~~~

For a monic integer polynomial $F$ with unit constant term use $`d_F=\deg F`$, $`H_F=\ln M(F)`$, $`f_F(w)`$ for the log volume of its first $w$ coefficient shifts, and $`E_F(w)=f_F(w)-wH_F`$.

Suppose $`b_j\to0`$. The last equal codimensions at $n$ and $2n$, specified below, give polynomials $G$ and $A$ with $A\mid G$. Write

~~~math
    D=d_G,\quad h=H_G,\quad Y=n(t-h),\quad \ell=\ln(1/t),\qquad
    g_j=\frac{f_G(2n-D)+vD-C_{2n}(x)}{2nt}\ge0 .
~~~

Thus $`g_j`$ is the additional saving over using all the fitting shifts of $G$ again at $2n$. Both $G$ and $A$ vanish at $x$ and have a nontorsion root.

**Theorem.** There are absolute constants $\kappa>0$ and an integer $K\ge1$ such that, uniformly in the choice of ties,

~~~math
 \boxed{\begin{aligned}
      G/A\text{ has only roots of unity}
          &\quad\Longrightarrow\quad
                    g_j\ll t^\kappa\,\frac{Y}{nt},
      \\ G/A\text{ has a nontorsion root}
          &\quad\Longrightarrow\quad b_{j+K}\le \tfrac34 b_j .
 \end{aligned}}                                                        \tag{1}
~~~

The first case includes $G=A$. In particular for $`0\le\eta<\kappa`$,

~~~math
          \sum_{j:\ H_A=h}\frac{g_j}{b_j^\eta}<\infty .
                                                                         \tag{2}
~~~

The second case can occur at most $O(\ln J)$ times through index $J$. Even those indices can be omitted from the convergence test. For the fixed $K$ in (1), define at all rates

~~~math
                 \mathcal X=\{j:b_{j+K}\le 3b_j/4\}.
~~~

The uniform exponential bound for ordinary subset sums in the [original prime question](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) is equivalent to

~~~math
           \boxed{\displaystyle
            \sup_{0\lt z<1}\ \sum_{j\notin\mathcal X}a_j z^j<\infty .}       \tag{3}
~~~

At small rates outside $\mathcal X$ one can therefore test just the loss from keeping the polynomial, up to the summable error (2). We do not show that the series in (3) converges.

## The two nested polynomials

Work with the prime kernel at all widths $w\le2n$. Use the greatest-rank lattice minimizing log covolume plus $v$ times codimension, and let $k(w)$ be its codimension. By monotonicity and concatenation,

~~~math
            C_w(x)\le C_{2n}(x)\le 2nt<\ln p .
~~~

Consequently the lattices are saturated in the ambient integer lattices, since the saturation index divides $p$ and is at most the covolume. By [nesting and consecutive widths](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) both paddings embed the lattice at each width in the next. In $[n/2,2n]$ the codimensions are positive, bounded by $2nt/v=o(n)$, and nonincreasing since the lattices have positive rank.

For $m=n,2n$ take the last $w\in[m/2,m)$ with $`k(w)=k(w+1)=d_F`$. This exists by the codimension bound and $`m-w\le d_F+1`$. At $w$ the lattice consists of all fitting multiples of one primitive polynomial $F$ of degree $`d_F`$ with nonzero endpoints. It vanishes at $x$. Its log measure is $O(t)$ by Jensen on the fitting shifts, so both endpoints are units. Take the monic sign. The order condition excludes a cyclotomic factor vanishing at $x$ by the [totient estimate in the lift](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima). Thus $F$ has a nontorsion root.

Call the two polynomials $G,A$ in order of increasing width. The second fitting lattice contains the padded first one, proving $A\mid G$. The [concavity argument (5)](a-summable-comparison-on-a-single-prime-cycle.md#the-same-polynomial-at-three-widths) gives, at each corresponding $m$,

~~~math
      C_m(x)\le f_F(m-d_F)+v d_F
            \le f_F(m)+v d_F\le C_m(x)+O(t d_F).                       \tag{4}
~~~

Indeed the $`w-d_F`$ shifts at $w$ cost at most $`C_m(x)-v d_F`$, and adding $`O(d_F)`$ shifts costs $`O(t d_F)`$. In particular $`g_j\ge0`$. The same argument at $n$ and the [degree saving (6)](a-summable-comparison-on-a-single-prime-cycle.md#the-same-polynomial-at-three-widths) give, for some absolute $\delta>0$,

~~~math
 \begin{gathered}
        0\lt h\lt t,\qquad D\ell\ll t^\delta Y,\qquad E_G(n)=Y+O(D),
        \\ E_F(n)\ge n(t-H_F)-vD
              \quad(d_F\le D,\ F\text{ has a nontorsion root}).
 \end{gathered}                                                        \tag{5}
~~~

The last inequality uses global minimality over native readings at $n$, so a trial at any nontorsion root of $F$ suffices. Here and below $F$ is monic integral with unit constant term. The proof of the degree saving uses (4) and this global comparison, both valid for the polynomial extracted directly in the prime kernel.

## A fixed future drop

Suppose $B=G/A$ has a nontorsion root. We have $`E_G(n)\ll nt`$ and $`E_A(n)\le E_A(2n)\ll nt`$ by (4). Thus $`E_B(n)\ll nt`$ as well. We recall the elementary estimate used here,

~~~math
      E_V(w)\ll E_{UV}(w)+E_U(w)+d_{UV}\qquad(w\gg d_{UV}),            \tag{6}
~~~

with a sufficiently large absolute width constant. Indeed, in the [capped maximum (3) and pairing bounds (4)](many-dense-cuts-at-a-small-binary-rate.md#estimates-for-any-divisor), test the optimizer of $V$ against the difference of the folded measures of $UV$ and $U$. If its energy is $e$ and $`M=\mathcal L_{UV}(w)+\mathcal L_U(w)`$, the objective is at most $2\sqrt{M e}+3M-e/2\ll M$. This proves (6).

For either $F=A,B$, [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_F(2^K n)\ll nt`$ with an absolute constant for each fixed $K$ and sufficiently small $t$ depending on $K$. Indeed $`\ln(n/d_F)\ge\ell-O(1)`$, so the ratio of the logarithms is eventually at most two. The fitting shifts at a nontorsion root give a global trial at $2^K n$, hence

~~~math
              b_{j+K}\le\min(H_A,H_B)+O(2^{-K}t)
                            \le h/2+O(2^{-K}t).
~~~

Fix $K$ large enough to prove the second assertion in (1).

## A list of primes for the nontorsion part

For the remainder of the proof of (1) write $S$ for the product of all noncyclotomic irreducible factors of $G$ with their multiplicities. Assume that $G/A$ is cyclotomic, so $S$ is also the noncyclotomic part of $A$. We have

~~~math
                 E_G(2n)\ll Y,\qquad E_A(2n)\ll Y .                   \tag{7}
~~~

The first bound follows by width comparison. For the second use (4) and $`C_{2n}(x)\le f_G(2n-D)+vD`$, since $`H_A=h`$.

We need $m\asymp Q/\ell$ primes $q\in[Q,4Q)$, with $Q=t^{-a}$ and $a$ one of two fixed positive constants at most $1/4$, such that

* each power is injective on the distinct roots of $S$,
* each complex number is the $`q`$th power of a root of $S$ for at most $J$ of the primes, where $J/m\ll t^{c}$ for some absolute $c>0$.

Here and below a positive absolute exponent $c$ may decrease from line to line. We give the proof, including the case of small $D$.

If $h/t\ge t^{0.05}$ take $a=1/4$. The [centering proof](injectivity-at-power-sized-primes-for-global-minima.md#comparing-the-quadratic-terms) works under (5) with the following final change. If a collision occurs along a sequence, the case $Y=o(nt)$ is excluded there without the degree lower bound. Otherwise pass to a subsequence with $Y/(nt)$ tending to a positive limit. For the centered polynomial the lower bound in (5) is at least $Y+nh/2-vD$, since its log measure is at most $h/2$. Retaining this term gives

~~~math
                  D\ell+nh\ll D+Y/\sqrt q ,
~~~

since the errors in (5) are $O(D)$. Absorb $D$ and use $nh\ge t^{0.05}Y$, a contradiction.

If $`h/t<t^{0.05}`$ choose instead an absolute $a\in(0,0.05)$ sufficiently small. Write $`G_{q,i}`$ for the powered layers in decreasing order of multiplicity at each image, including zeros among the $q$ preimages. If two distinct nontorsion roots have the same image, both first layers have nontorsion roots. By (5), interleaving and the [width increment estimate (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
 \begin{aligned}
       2nt-nqh-2vD
         &\le E_{G_{q,1}}(n)+E_{G_{q,2}}(n)
         \\ &\le E_G(2qn)+Dqh
              \le (1+O(a)+o(1))Y .
 \end{aligned}
~~~

The last estimate uses $\ln(n/D)\gg\ell$ and $\ln(2q)\le a\ell+O(1)$, with absolute constant in $O(a)$. Since $qh=o(t)$, this is impossible for small enough $a$.

Start with all primes in the selected interval. To obtain the overlap bound use [the global forward cut (3)](a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-comparison-allowing-errors), now with rank exponents $a/5,2a/5$ and initial costs at most $\Lambda+O(D)$ by (5). Here $\Lambda$ is the minimum of $`\mathcal L_F(n)`$ over divisors of $G$ with a nontorsion root. To recall why that cut applies, at each prime choose a nontorsion root maximizing the $q$-adic valuation of its absolute logarithmic height relative to a fixed nontorsion root, restricting to positive rational ratios. Its image cannot occur at another prime, since a preimage there would increase this valuation. At the same prime use injectivity. Thus each residual divisor after the cut has a nontorsion root. The proof there works for either exponent $a$, since the stride and list sizes are at most $4t^{-1/4}$ and the rank exponents are fixed in $(0,1/4)$.

For a rank $J\le t^{-2a/5}$ it gives removed divisors $`R_q`$ of total excess $`\sum_q E_{R_q}(n)\ll m t^cY`$, using (5). The residual list has fewer than $J$ positive incoming entries per image. Each $`R_q`$ with a nontorsion root costs at least $Y-vD$ by (5), so discarding these primes leaves a proportion $1-O(t^c)$. On the remaining list the entire $S$ survives. This proves both properties, using $m\asymp Q/\ell$ also for the remaining number of primes.

## Separating the cyclotomic factors at either width

Use the following two choices of $F,w$,

~~~math
                         (G,n),\qquad (A,2n).
~~~

In each case $F=S C$ with $C$ cyclotomic, possibly one, and $`E_F(w)\ll Y`$. In this section write $`\mu_P`$ for the sum of the folded Poisson probabilities of a polynomial $P$, $\mathcal B$ for the circle pairing with kernel $`-\ln|2\sin\pi x|`$ and $\mathcal E$ for its energy. Write $`\mathcal L_P(u)`$ for the maximum of $`\mathcal B(\nu,\mu_P)-\mathcal E(\nu)/2`$ over densities of mass $`d_P`$ capped by $`u+d_P`$. Use [the density and pairing bounds (3)–(4)](many-dense-cuts-at-a-small-binary-rate.md#estimates-for-any-divisor). In particular

~~~math
   E_P(u)\le\mathcal L_P(u)=u\Delta_P+\mathcal E(\nu_P)/2
                    \le E_P(u)+d_P/2,\qquad
   V*\nu_P\le V*\mu_P+\Delta_P ,
~~~

where $V$ is the kernel and $`\nu_P`$ an optimizer at $u$. All uses are at widths large compared with the degrees.

For each retained prime take the second powered layer $`I=F_{q,2}`$ and put

~~~math
        R_q^*=\gcd(F,I(T^q)),\qquad F_q=F/R_q^*=S C_q .
~~~

The layers $2,\ldots,q-1$ are identical cyclotomic polynomials by injectivity on $S$ and the preimage orders of roots of unity. Interleaving as in (6) of the density link gives $`W=E_I(w)+d_I\ll Y/q`$. The surviving cyclotomic roots have orders prime to $q$, since in a fiber the $q-1$ preimages of order divisible by $q$ have identical multiplicity, or all $q$ preimages do. Thus $`C_q\mid C(T^q)`$.

We claim

~~~math
         E_{F_q}(w)+c_0 E_{R_q^*}(w)
                       \le E_F(w)+O(t^cY)                             \tag{8}
~~~

for an absolute $`c_0>0`$. Use [the two sides of a cut (8)–(9)](many-dense-cuts-at-a-small-binary-rate.md#a-cut-in-either-direction) at rank two, assigning $s=\lfloor w\sqrt t\rfloor$ to $`R_q^*`$ and $w-s$ to $`F_q`$. To make the range and error explicit, the estimates there give

~~~math
 \begin{aligned}
 (1-\sqrt t) E_{F_q}(w)+c_0 E_{R_q^*}(w)
      \le\mathcal L_F(w)+O\left(
        \sqrt{W E_{F_q}(w)}+\frac{DW}w+qDt+\frac{qD}{s} E_{F_q}(w)
                                    \right).
 \end{aligned}
~~~

Indeed the block and width estimates at $s,w,2qw$ require only $q\le4t^{-1/4}$, $D\ll Y/\ell$, $Y\le nt$, $`H_F\le t`$. In particular $qD/s\ll t^{1/4}$, and the pushforward in that calculation has just one layer. First absorb to get $`E_{F_q}(w)\ll Y`$, then use $W\ll Y/q$, $D\ll t^\delta Y$ and $`\mathcal L_F(w)\le E_F(w)+D/2`$. This proves (8).

Put $`Z=\mathcal L_S(w)`$, and take the optimizer $\nu$ of $S$ at $w-s$. Its mean error is $\Delta\ll Z/w$. We now prove

~~~math
              \frac1m\sum_q\mathcal B(\nu,\mu_{C_q})
                               \ge -O(t^c(Y+Z)).                     \tag{9}
~~~

Write $`\rho=\sum_q(\pi_q)_*\nu`$, where $`\pi_q`$ multiplies by $q$ on the circle. Its mass is at most $mD$ and density at most $mw$. We have

~~~math
                         \mathcal E(\rho)\ll Jm Z .                  \tag{10}
~~~

For details, sort the powered layers of the repeated input $S$ across all the retained primes. There are at most $J$ nonconstant outputs $`V_i`$. By [sorting (6)](forward-decay-with-unequal-widths.md#widths-and-sorting) at width $2mw$, their total $`\mathcal L_{V_i}(2mw)`$ is $O(mZ)$. The kernel identity in the [interaction calculation](forward-decay-with-unequal-widths.md#interaction-at-the-selected-rank) gives $`V*\rho\le\sum_i V*\mu_{V_i}+\sum_q q\Delta`$. Integrate against $\rho$ and use the upper pairing bound at $2mw$ for each output. This gives

~~~math
        \mathcal E(\rho)
            \ll\sqrt{Jm Z\,\mathcal E(\rho)}+mZ+
                                         m^2QD Z/w .
~~~

Since $mQD/w\ll\sqrt t$, this proves (10).

By (6), $`\mathcal L_C(w)\ll Y+Z`$. The lower pairing bound at $C$ now gives

~~~math
      \frac1m\mathcal B(\rho,\mu_C)
           \ge -O\big(\sqrt{J/m}\sqrt{Z(Y+Z)}+(D/w)(Y+Z)\big).
~~~

The left pairing before division by $m$ is $`\sum_q\mathcal B(\nu,\mu_{C(T^q)})`$. The quotient $`C(T^q)/C_q`$ is cyclotomic and coprime to $S$, so the folded resultant bound gives

~~~math
       \mathcal B(\nu,\mu_{C(T^q)/C_q})\le qD(h+\Delta)
                                     \ll t^{3/4}(Y+Z).
~~~

Subtracting and using $J/m\ll t^c$ proves (9).

Test $\nu$ plus the constant $`d_{C_q}`$ in the maximum for $`F_q`$ at $w$. The constant contributes zero to all the pairings and the cap is respected. By (8), (9) and concavity under mixing with the constant density,

~~~math
       (1-\sqrt t)Z\le \mathcal L_S(w-s)
                    \le E_F(w)+O(t^c(Y+Z)).
~~~

This first gives $Z\ll Y$ and then

~~~math
                         E_S(w)\le E_F(w)+O(t^cY).                    \tag{11}
~~~

## Recovering the cost of the full polynomial

Return to $(F,w)=(G,n)$. Since $`H_{F_q}=h`$, (5) gives $`E_{F_q}(n)\ge Y-vD`$. Therefore (8) implies $`E_{R_q^*}(n)\ll t^cY`$ for each retained prime. By the lower pairing bound, $`\mathcal B(\nu,\mu_{R_q^*})\ge-O(t^cY)`$, decreasing $c$ if needed. As $`C=C_q R_q^*`$, (9) now gives

~~~math
                     \mathcal B(\nu,\mu_C)\ge-O(t^cY).
~~~

Test $\nu$ plus the optimizer for $C$ at $s$ in the maximum for $G$ at $n$. Besides this pairing, the other cross term pairs the latter optimizer with $`\mu_S-\nu`$ and is at least $-D\Delta$. Thus

~~~math
     \mathcal L_G(n)\ge(1-\sqrt t)\mathcal L_S(n)+
                                    c_0 E_C(n)-O(t^cY),
~~~

by the width bound at $s$. Using (5) for $G,S$ gives $`E_C(n)\ll t^cY`$. Hence $`E_C(2n)\ll t^cY`$ by concavity.

In the next comparison take all optimizers and errors at $2n$. We have $`\mathcal L_G,\mathcal L_S\ll Y`$ by (7), (11). To bound $`\mathcal L_G`$ above, use

~~~math
 \begin{aligned}
  \mathcal B(\nu_G,\mu_S)-\mathcal E(\nu_G)/2
      &\le \mathcal E(\nu_S)/2+(2n+D)\Delta_S
       =\mathcal L_S+D\Delta_S,
  \\ \mathcal B(\nu_G,\mu_C)
      &\le\sqrt{2\mathcal L_C\mathcal E(\nu_G)}
                                    +(2n+D)\Delta_C\ll t^cY .
 \end{aligned}
~~~

The first line uses $`V*(\mu_S-\nu_S)=h_S^*-\Delta_S`$ with $`h_S^*\ge0`$ of integral $`\Delta_S`$, and completion of the square against $`\nu_S`$. Thus by (11) at $F=A$,

~~~math
                     E_G(2n)\le E_S(2n)+O(t^cY)
                               \le E_A(2n)+O(t^cY).
~~~

Since $`H_A=h`$, (4) proves $`2nt g_j\ll t^cY+D`$. This finishes (1).

## Omitting the exceptional indices

By [the comparison at three widths (7)](a-summable-comparison-on-a-single-prime-cycle.md#the-same-polynomial-at-three-widths),

~~~math
        1-b_j/b_{j-1}\ll Y/(nt)\ll a_j\le 1-b_{j+1}/b_j .
~~~

Decrease $\kappa$ below one. Equation (2) follows by integrating $s^{\kappa-\eta-1}$ over the successive intervals $`[b_{j+1},b_j]`$. In fact

~~~math
       a_j-g_j
          =\frac{Y}{2nt}\big(1+O(1/\ell)\big),
~~~

by (5), the width increment bound from $n$ to $2n$, and concavity to change $2n$ to $2n-D$ shifts.

For small rates the minimizing native reading has degree below $n$, and its log measure is at most $`b_j`$ by the leading coefficient bound. Thus the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md) gives $`b_j\gg(\ln j/j)^3`$. By monotonicity of $`b_j`$, each index of $\mathcal X$ costs at least $\ln(4/3)$ in the sum of $`\ln(b_j/b_{j+K})`$. Summing through $J$ telescopes with multiplicity at most $K$, so $`\#(\mathcal X\cap[1,J])=O(\ln J)`$. This also holds when the limit is positive.

If the limit is positive, the whole series at $z=1$ converges by the [original comparison (4)](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima). If the limit is zero and $\mathcal X$ is finite, omitting its terms preserves divergence. If $\mathcal X$ is infinite, its counting bound gives infinitely many $j\in\mathcal X$ followed by a gap of at least $K$ indices outside $\mathcal X$. These following blocks are disjoint. In each,

~~~math
         \sum_{i=j+1}^{j+K} a_i
            \gg\sum_{i=j+1}^{j+K}(1-b_i/b_{i-1})
            \ge 1-b_{j+K}/b_j\ge 1/4 .
~~~

Thus the restricted series already diverges at one. Nonnegativity and monotone convergence prove (3). Even after omitting all these indices, the remaining series of losses from keeping $G$ has no proved uniform bound.
