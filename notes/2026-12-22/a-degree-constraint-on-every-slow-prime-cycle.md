# A degree constraint on every slow prime cycle

## The bound at an individual prime

Take an $N$-bit prime $p$, a multiplier $x$ of order at least $N$ and independent fair subsets of $`\{0,\ldots,N-1\}`$. Let $u$ be minus the natural logarithm of the probability that their sums of the powers $x^i$ agree modulo $p$. Suppose $u=o(N)$. This includes every sequence where the number of distinct ordinary sums is $\exp(o(N))$.

There exists a monic minimal polynomial $P$ of a nontorsion algebraic unit with $P(x)=0\bmod p$. With $d=\deg P$ and $H=\ln M(P)$ it has $H\ll u/N$. Put

~~~math
 \begin{gathered}
     Z=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad
       X=dZL,\qquad n=\lceil dZ^4 L^2\rceil,
     \\ \ell=\min(L,\ln(N/u)),\qquad
        B=1+\frac{J_P(n)}X ,
 \end{gathered}
~~~

where $`J_P(n)`$ is the log volume of the first $n$ coefficient shifts minus $nH$.

**Theorem.** We can choose $P$ so that with absolute implied constants,

~~~math
       \boxed{\displaystyle
               u\gg d Z\sqrt{\frac{L\ell}{B}},\qquad
               B\ll 1+\frac{\ln d-\ln|\mathop{\mathrm{disc}}P|/d}{ZL}.} \tag{1}
~~~

There is no exceptional set of primes. The first inequality holds for **every** nontorsion irreducible factor of the collision polynomial in (2) below. At least one such factor vanishes at $x$. For example a bounded $B$ forces $dZ\sqrt L=o(u)$, since $\ell\to\infty$. If $u/N$ is at most a fixed positive power of $H$, it forces $dZL\ll u$, with constant depending on that power and the bound for $B$. The second bound follows from the [evaluation row estimate](the-angular-correction-from-crowded-arcs.md#two-bounds-from-the-discriminant) since $\ln(1+n/d)=O(L)$ and the discriminant defect is at least $-2H$ by Hadamard.

This is a necessary condition. It still permits small degrees compared with $N$ or large $B$, and does not prove that $u/N$ has a uniform positive lower bound.

## The polynomial at the given prime

Use the [single logarithm collision estimate (1)](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#ordinary-collision-cost-at-the-short-length). It supplies a monic unit polynomial $G$ of degree $D$ such that

~~~math
    G(x)=0,\qquad D\ln(N/u)\ll u,\qquad
    H_G=\ln M(G)\ll u/N,\qquad D_G(N-D)\ll u ,                       \tag{2}
~~~

where $`D_G`$ denotes log volume before subtraction. By the [order argument after (5)](../2026-12-21/a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-lattice-and-its-first-interval-of-shifts) no cyclotomic factor of this polynomial vanishes at $x$ for sufficiently small $u/N$. Take any nontorsion irreducible factor $P$. Then $`H\le H_G`$, $d\le D$ and $Z,L,\ell\to\infty$.

First assume $P$ has no pure substitution. We prove the first estimate in (1) by contradiction. On a subsequence assume

~~~math
       u=o(d Z\sqrt{L\ell/B}),\qquad
       D=o(d Z\sqrt{L/(B\ell)}),\qquad
       B=o(Z^2 L/\ell).
~~~

The second follows from (2) and the first, and the third from $D\ge d$. In particular all parameters used as powers of $Z$ below involve at most fixed powers, even though $B$ has no prescribed upper bound.

## Choosing the number of primes using the determinant

Take

~~~math
    Y=Z^2\sqrt{L\ell B},\qquad w=\lceil d Z^2 L^4\sqrt B\rceil,\qquad
    T=\lceil d Z\rceil .
~~~

There are $\asymp Y/L$ primes between $Y/2$ and $Y$ since $\ln Y\asymp L$. Use the [powered lists of (17)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#the-powered-polynomials-at-their-own-widths) at this new $w$. To recall the construction, for each prime $q$ let $`P_q`$ be the minimal polynomial of a $`q`$th power of a root of $P$, and $`e=d/\deg P_q`$. The list $`U_q`$ is $`P_q`$ when $e=1$ and $`P_{q^2}(T^q)`$ otherwise, using $T$ here as polynomial variable. Write $`h=\deg U_q/d`$, equal to $1$ or $q/e$ respectively. The normalized optimizer $`\rho_q`$ for $`U_q`$ at $w$, divided by $h$, has mass $d$ and satisfies

~~~math
     \mathcal E(\rho_q)\ll B X,\qquad
     V*\rho_q\le V*m_{U_q}/h+O(\sqrt B/(ZL^2)).                      \tag{3}
~~~

Here we use the folded measures, logarithmic kernel and density formula in the linked proof. To verify the new dependence on $B$, $w/(dq)\gg L^3$ and $qw/d$ is at most a fixed power of $Z$. The same interleaving proof gives

~~~math
     J_{U_q}(w)
         \le hJ_P(4q^2\lceil w/q\rceil)+d h^2(q+1)H
         \ll h B X +d h^2(q+1)H
~~~

by [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). In particular $qH\ll\sqrt{L\ell B}/Z=o(L)$, and $d q^2H\ll d Z L\ell B\le B X L$. The potential error is bounded by $`(J_{U_q}(w)+dh/2)/(wh)`$, proving (3).

Take the optimizing density $\nu$ of $G$ at width $m=\lceil a u\rceil$ for a fixed sufficiently large absolute $a$. We have $m\le N-D$ eventually and $m/D\to\infty$. Hence $`J_G(m)\ll u`$, $\mathcal E(\nu)\ll u$, and $`V*\nu\le V*m_G+O(1)`$.

## Simultaneous correlations

Use the vectors $`v_q=v_T(\rho_q)`$ and $`y=v_T(\nu)`$ from [the mask calculation (6)–(8)](almost-full-entropy-on-every-mask-up-to-the-square-root-logarithm.md#the-correlation-with-the-powered-lists). In particular each coordinate of $`v_T(\nu)`$ is the Fourier coefficient at $j\ge1$ times $`\sqrt{w_j(T)/(dj)}`$ for the finite minorant weights. By (3) and the folded resultant bound,

~~~math
     \|y\|^2\ll u/d,\quad
     \|v_q\|^2\ll B ZL,\quad
     \langle v_q,v_r\rangle\le C YH\quad(q\ne r).                   \tag{4}
~~~

Indeed the lists are coprime, the minorant costs $O(d/T)$ and the two potential errors in (3) are $O(YH)$.

Omit primes for which $G$ shares a degree $d$ factor with $`U_q`$. This omits at most $D/d=o(Y/L)$ primes. On the remaining lists, repeating the proof of (7) at the mask link gives

~~~math
 \begin{aligned}
    \langle y,v_q\rangle\le{}&
      -(1-1/q)\ln q+(D/d)qH+H_G
      \\ &+O\left(1+D/T+\frac{D\sqrt B}{d Z L^2}\right)
            +O\left(\frac{\sqrt{u B X}+B X/\sqrt q}{d\sqrt q}\right).
 \end{aligned}                                                       \tag{5}
~~~

Here are the details for the last term. The only possible shared factor is $`P_q`$ at $e>1$. It has degree $d/e$ and accounts for $1/q$ of the list. Every other factor contributes its degree times at least $\ln q$ to the log resultant against $G$, because $P\mid G$. Treat $`P_q`$ separately if shared. By interleaving, $`eJ_{P_q}(m)\le J_P(2qm)+dqH/e=O(B X)`$, since $m/d$ is bounded by a fixed power of $Z$ on the chosen subsequence. Its optimizer costs $O(B X/e)$ in energy. Thus the pairing with $\nu$ costs at most $O(\sqrt{u B X/e}+B X/e)$ by Cauchy–Schwarz and the density cap. Divide by $dh=dq/e$ and use $e\le q$ for (5).

The second term on the right in (5) is $o(L)$ by the bound on $D$ and $YH\ll\sqrt{L\ell B}/Z$. Also $D/T=o(\sqrt L)$, and the two parts of the last error are respectively $o(\sqrt L)$ and $O(\sqrt{B L/\ell}/Z)=o(L)$ by the contradiction assumptions. Thus $`\langle y,v_q\rangle\le-(2-o(1))L`$.

On the other hand the average $v$ over the retained primes satisfies, by (4),

~~~math
       \|v\|^2\ll\frac{B Z L^2}{Y}+YH
                   \ll\frac{\sqrt B\, L^{3/2}}{Z\sqrt\ell}.
~~~

Now $`\|y\|^2\|v\|^2=o(L^2)`$, contradicting Cauchy–Schwarz. This proves (1) without pure substitutions.

## Pure substitutions

Let $`P(T)=P_0(T^r)`$ with $r$ maximal and let $\alpha$ be a root of $P$. The collision entropy at $\alpha$ on $N$ positions is at most $`D_G(N-D)+O(D)\ll u`$, since remainders modulo $G$ determine this reading, by [the Shannon entropy comparison in the proof of (11)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#a-consequence-with-no-degree-record-assumption). The residue classes modulo $r$ give independent readings at $\alpha^r$, determined separately because the first $r$ powers of $\alpha$ are independent over its $`r`$th power field. Thus at length $`N_0=\lfloor N/r\rfloor`$ the collision entropy $`u_0`$ at $\alpha^r$ satisfies $`r u_0\ll u`$. We have $r\le d\le D=o(N)$, $`N_0\sim N/r`$ and $`u_0/N_0\ll u/N`$.

Apply (2) in the integer model at this reduced width with polynomial $`P_0`$. It supplies a polynomial divisible by $`P_0`$ and the proof above needs only the four bounds or divisibilities in (2), with the prime-root condition replaced by divisibility. The reduced degree is $d/r$, the log measure stays $H$, and $`\min(L,\ln(N_0/u_0))\ge\ell-O(1)`$. The reduced determinant parameter is $O(B)$ since the shifts of $P$ split orthogonally into $r$ classes, and changing a floor to a ceiling costs at most a factor two by subadditivity. Therefore

~~~math
       u\gg r u_0\gg dZ\sqrt{L\ell/B}.
~~~

This completes the proof for each indicated factor. The [simultaneous transfer result](one-exceptional-set-for-every-mask-at-the-original-prime-width.md#transferring-the-collision-count) instead applies to all polynomials in its family, including ones that do not divide the collision polynomial, outside its stated exceptional set.
