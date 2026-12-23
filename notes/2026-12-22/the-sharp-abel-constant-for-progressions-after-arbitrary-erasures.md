# The sharp Abel constant for progressions after arbitrary erasures

## Two finite counts

Let $p$ be prime, $`n=\lceil\log_2p\rceil`$ and $x$ a nonzero residue of order at least $n$. For a nonempty set $I\subseteq[0,n)$ of integer positions put

~~~math
    S(I)=\ln\left|\left\{\sum_{i\in I}\xi_i x^i\bmod p:
                                       \xi_i\in\{0,1\}\right\}\right|.
~~~

Write $s(n)$ for the minimum of $S([0,n))/n$ at this bit length. Fix $w>0$. For a prime $q$ and $1\le t\le q$ let $`N_q(t,w)`$ count nonzero steps $a\bmod q$ for which

~~~math
         S(I)\le w|I|,\qquad
         I\bmod q\subseteq u+a[0,t)\bmod q                            \tag{1}
~~~

for some translate $u$ and some nonempty $I$. All erasures are allowed, including those leaving a vanishing fraction of the positions. Put

~~~math
                 D_{p,x}(w)=\min_{q\in\mathcal Q_n}
                       \max_{1\le t\le q}\frac{N_q(t,w)}{t}.
~~~

Use either of the following conventions throughout.

* For progressions of **individual positions**, take the single first prime $q>n$. Reduction mod $q$ embeds the positions with no repetitions. In fact any one prime $q>n$ works.
* For progressions of **long rows**, take the primes $`\sqrt n<q<4\sqrt n`$. The minimum selects a single stride before testing all lengths. One can use any list of at least $\lceil(\ln n)^4\rceil$ distinct primes in this interval for large $n$.

The long-row choice differs from the [earlier rule comparing two row counts](the-critical-constant-in-a-single-width-abel-test.md). The argument does not require any search over strides in the first convention.

Let $h(n)$ be the least positive log Mahler measure of an algebraic unit of degree at most $n$.

**Theorem.** Uniformly as $n\to\infty$ and $w\to0$,

~~~math
 \boxed{\begin{aligned}
      D_{p,x}(w)&\le (2+o(1))\,w/h(n),
      \\ D_{p,x}(w)&\le (1+o(1))\,w/h(n)
                        &&\text{if }w/h(n)\text{ stays bounded}.
 \end{aligned}}                                                       \tag{2}
~~~

If $w\le(1-\epsilon)h(n)$ for fixed $\epsilon>0$, all the counts vanish for sufficiently small $w$ and sufficiently large $n$. All upper estimates also hold with $S(I)$ replaced by minus the log of the largest atom for independent fair bits.

In particular the count at rate $w$ is $O(tw/h(n))$ for all sufficiently small fixed $w$. The proof constructs one measure on positive differences of positions. A slow mask forces a large part of this measure into a short interval after multiplying by $a^{-1}$. A count of triples handles intervals much shorter than $q$.

## A single sequence of weights for all the masks

If any nonempty mask in the word satisfies the rate condition, the [covering and lift argument through (3)](the-sharp-abel-constant-after-shuffling-and-erasing.md#reducing-the-set-of-possible-witnesses) gives a nontorsion algebraic unit $\alpha$ of degree at most $n$ with $h(n)\le H=\ln M(\alpha)\le96w$. For every such mask there is a positive-rank lattice of integer relations among its $\alpha^i$ with

~~~math
                   \frac{\ln\det L}{\mathop{\mathrm{rank}}L}
                         \le v=(1+o(1))w .                            \tag{3}
~~~

Indeed use the lattice cost at threshold $\sqrt w$ in that argument. It is at most $`v|I|`$ for a common $v$ as above. Since $\sqrt w>v$, a minimizing lattice has positive rank and satisfies (3). The [Jensen bound (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit) gives $H\le v$. This proves the assertion about vanishing.

Take the finite Blaschke product over the conjugates of $\alpha$ inside the disk,

~~~math
        B(z)=\prod_{|\beta|<1}\frac{z-\beta}{1-\bar\beta z},\qquad
        g(z)=1-\overline{B(0)} B(z)=\sum_{j\ge0}g_j z^j .
~~~

Since $\alpha$ is a unit, $`|B(0)|=e^{-H}`$. On the circle $`|B|=1`$. Consequently, with $c=1-e^{-2H}$,

~~~math
       g_0=c,\qquad |g|^2=2\Re g-c,\qquad
       \sum_{j\ge1}|g_j|^2=c(1-c),\qquad |g_j|\le c\quad(j\ge1).
~~~

For the last estimate each $`g_j`$ is a Fourier coefficient of the nonnegative function $`|g|^2`$ of mean $c$. Put

~~~math
     \nu(j)=\frac{|g_j|^2}{c(1-c)}\quad(1\le j\lt n),\qquad
     \sum_j\nu(j)\le1,\qquad
     \max_j\nu(j)\le e^{2H}-1.                                      \tag{4}
~~~

For every $I$ satisfying (3), **some** $i\in I$ satisfies

~~~math
 \boxed{\displaystyle
     \sum_{\substack{1\le j\lt n\\i+j\in I}}\nu(j)
                \ge \delta:=\frac{e^{2H}-1}{e^{2v}-1}.}               \tag{5}
~~~

To prove this, put an integer basis of $L$ in echelon form with strictly decreasing **lowest** occupied exponents and apply Gram–Schmidt in that order. Each residual retains a nonzero integer coefficient at its lowest exponent $i$. Divide out $z^i$ and call the resulting polynomial $F$. It vanishes at every $\beta$ in the product because the original integer relations do, and the real orthogonalization preserves these zeros. Hence $F/B$ is a polynomial. In the circle inner product $F$ is orthogonal to $g$, since

~~~math
      \int F\bar g=F(0)-B(0)\int F/B=0
~~~

with normalized circle measure. By (3) some residual has squared norm at most $e^{2v}$. For that residual,

~~~math
      c^2\le c^2 |F(0)|^2
           \le (e^{2v}-1)\sum_{\substack{j\ge1\\i+j\in I}}|g_j|^2 .
~~~

This is (5). Only the original positions of the mask enter, even though the analytic function was defined by an infinite series.

## Reduction to intervals of a dilated measure

Let $\mu$ be the pushforward of $\nu$ to residues modulo $q$. We can select $q$ so that

~~~math
                   \mu(0)=o(\delta),\qquad
                   m:=\max_r\mu(r)=o(1).                             \tag{6}
~~~

For $q>n$ this is immediate from (4), with $\mu(0)=0$. For $M$ candidate primes larger than $\sqrt n$, each positive integer below $n$ is divisible by at most one candidate. The same holds for each nonzero difference in absolute value. Averaging over the primes gives

~~~math
         \mathbb E_q \mu(0)\le 1/M,\qquad
         \mathbb E_q\sum_r\mu(r)^2\le e^{2H}-1+1/M.
~~~

Choose one prime with both quantities at most three times their respective bounds. By the [degree estimate (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime), $\delta\gg h(n)/w\gg(\ln\ln n/\ln n)^3$ for small $w$. Thus $M\ge(\ln n)^4$ suffices. Such a list exists for all large $n$. Indeed with $`\vartheta(y)=\sum_{p'\le y}\ln p'`$ over primes, the central binomial coefficient gives $y\ln 2-o(y)\le\vartheta(y)\le2y\ln2+o(y)$. For the lower bound the prime powers of exponent at least two contribute $O(\sqrt y\ln y)$ to the log bound for the coefficient. For the upper bound sum the estimates for $\vartheta(y)-\vartheta(y/2)$ over dyadic scales.

For a uniform nonzero $b=a^{-1}\bmod q$, write $`\mu_b`$ for the image under multiplication by $b$. By (1) and (5) a counted step requires an interval of $t$ consecutive residues **containing zero** with $`\mu_b`$-mass at least $\delta$. In particular the mass within $t-1$ of zero is at least $\delta$. Every nonzero residue is sent uniformly to the nonzero residues. Thus

~~~math
               \frac{N_q(t,w)}{t}\le
                    \frac{2(t-1)}{t(\delta-\mu(0))}.                \tag{7}
~~~

This proves the first estimate of (2), uniformly even as $\delta$ tends to zero. We next save the factor two for $\delta$ bounded below.

## Three points in a short interval

Here is the finite-group estimate we use. For a nonnegative measure $\mu$ of total mass at most one on $\mathbb Z/q\mathbb Z$, with largest atom $m$, write $\theta=t/q$. For $\delta\ge6m$ and $\delta>0$,

~~~math
   \Pr_b\{\text{some interval of length }t\text{ has mass at least }
                    \delta\text{ under }\mu_b\}
          \ll \delta^{-3}\theta(\theta+\sqrt m).                    \tag{8}
~~~

In fact an interval of mass $s\ge\delta$ accounts for at least $s^3-3ms^2\ge\delta^3/2$ ordered triple mass on distinct residues. For a fixed such triple $i,j,k$, the two nonzero differences after multiplication by $b$ must lie, with signed representatives, in $[-t,t]^2$. They belong to

~~~math
      \Lambda_\xi=\{(r,s)\in\mathbb Z^2:s\equiv \xi r\bmod q\},
                       \qquad \xi=(k-i)/(j-i)\bmod q.
~~~

Let $`\ell_\xi`$ be the Euclidean length of a shortest nonzero vector. The number of nonzero lattice points in this square is $`O(t^2/q+t/\ell_\xi)`$. Indeed the lattice has determinant $q$, and its lines parallel to a shortest vector have spacing $`q/\ell_\xi`$, by completing that primitive lattice vector to a basis. Each such line has $`O(1+t/\ell_\xi)`$ points in the square, and if $`\ell_\xi>\sqrt2 t`$ there are no nonzero points. Each point determines at most one $b$ since $j-i\ne0$.

The total triple weight of any given $\xi$ is at most $m$, by first fixing $i,j$. At most $O(R^2)$ residues have $`\ell_\xi\le R`$ for $R\ge1$, since a nonzero vector of length below $q$ determines its slope and the bound is trivial for $R\ge q$. Hence the weighted sum of $`1/\ell_\xi`$ over triples is at most

~~~math
                     \int_0^1\min(1,Cm/u^2)\,du\ll\sqrt m.
~~~

Averaging the lattice count divided by $q-1$ and using the required triple mass proves (8).

We also need the following consequence of $m\to0$. For any fixed $\epsilon>0$, with probability tending to one, every cyclic interval $J$ satisfies

~~~math
                         \mu_b(J)\le |J|/q+\epsilon .                 \tag{9}
~~~

To see this, place residues on the circle by division by $q$. At any fixed nonzero frequency $r$ and $`q>|r|`$, orthogonality gives

~~~math
           \mathbb E_b|\widehat{\mu_b}(r)|^2
                   \le \frac{q}{q-1}\sum_i\mu(i)^2\le2m.
~~~

Enclose all arcs in arcs from a fixed finite grid with added length below $\epsilon/4$, allowing the full circle. Majorize the grid arcs by continuous piecewise linear functions of integral at most their length plus $\epsilon/4$. Approximate each uniformly from above with error at most $\epsilon/4$ by a trigonometric polynomial, for instance by Fejér means and a constant correction. All the finitely many nonconstant Fourier terms then tend to zero in probability. The total mass is at most one, proving (9).

To finish (2), suppose $w/h(n)$ stays bounded and take any sequence of $t$. Pass to a subsequence along which $\theta$ and $\delta$ converge, with $\lim\delta>0$. If $\theta\to0$, (8) gives $`N_q(t,w)/t\to0`$. If $`0<\lim\theta<\lim\delta`$, the same conclusion follows from (9). Otherwise $`N_q(t,w)/t\le1/\theta\le1/\delta+o(1)`$. Since $1/\delta\le(1+o(1))w/h(n)$, this proves the second estimate uniformly in $t$.

## Ordinary and Abel means at the original bit length

At $n=2^j$ let $`s_j=s(n)`$, choose $A>1$ fixed, and put

~~~math
           w_j=\min(\lambda,A s_j),\qquad
           C_j=\max_{p,x}D_{p,x}(w_j).
~~~

Take $\lambda>0$ sufficiently small. For either convention on $`\mathcal Q_n`$, **if uniform exponential growth fails** then

~~~math
 \boxed{\displaystyle
      \lim_{L\to\infty}\left(\frac1L\sum_{4\le j\le L} C_j^{1/3}\right)^3
       =\lim_{z\uparrow1}\left((1-z)\sum_{j\ge4} C_j^{1/3}z^j\right)^3
       = A .}                                                       \tag{10}
~~~

The logarithmic versions with weights $1/j$ and $z^j/j$ give the same value. **If uniform exponential growth holds**, for all sufficiently small caps $\lambda$ the coefficients eventually vanish, by the covering bound $`S([0,n))/n\le192 w_j`$ whenever a witness exists.

Here is the lower bound for (10). Under failure, $`s_j\to0`$ by the [fixed-unit argument](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test). At a minimizing input, for every $q$ take $t=\lceil q/A\rceil$. For each step, averaging over translates finds one containing at least $nt/q\ge n/A$ positions. Taking all these positions gives $`S(I)\le n s_j\le w_j |I|`$ by padding, for all sufficiently large $j$. Thus $`C_j\ge A-o(1)`$, even with the minimum over strides.

For the upper bound let $`H_j=h(2^j)`$, $`l_j=\lceil12\log_2 j\rceil`$ and $`R_j=H_{j-l_j}/H_j`$ at large indices. The [degree comparison and telescoping estimate (9)](the-sharp-abel-constant-after-shuffling-and-erasing.md#the-limiting-abel-constant) give

~~~math
         s_j/H_j\le R_j+o(1),\qquad
         R_j\ge1,\qquad \sum_j(R_j^{1/3}-1)/j<\infty
~~~

with the sum starting sufficiently late. By (2), $`C_j\le(2+o(1))A R_j`$ everywhere and $`C_j\le(1+o(1))A R_j`$ when $`R_j\le2`$. In particular, for an absolute constant $C$,

~~~math
            |C_j^{1/3}-A^{1/3}|\le o(1)+C A^{1/3}(R_j^{1/3}-1)
~~~

since for $`R_j>2`$ the last difference controls $`R_j^{1/3}`$. The mean of the right side tends to zero, by splitting the convergent series at a fixed large index and using $1/L\le1/j$ for $j\le L$. Partial summation and Abel summation as in the cited proof give (10) and the logarithmic versions.

Thus one fixed prime $q>n$, one multiplicative step and arbitrary translations and deletions suffice for the exact constant. The test uses no averaging over permutations. The proof also gives the following uniform conclusion on every subsequence with $`R_j\to1`$. At every minimizing pair and every fixed $\epsilon>0$, for all but $o(q)$ steps the first $t$ admitting (1) lies in

~~~math
                       (1-\epsilon)q/A\lt t\le\lceil q/A\rceil .
~~~

Use the prime from (6) for the long rows. Indeed the lower endpoint follows from (9) and $\delta\ge 1/A-o(1)$, and the upper endpoint holds for every step.

The strict inequality below $A$ in (10) for a single $A>1$ and cap $\lambda>0$ would contradict failure. The estimate (2) reaches the critical constant. It gives no strict margin.

## An unconditional bound in terms of the prefix length

There is a single admissible choice of $q$ for which, at the given sufficiently small rate $w>0$ and for all $1\le t\le q$,

~~~math
   \boxed{\displaystyle
        N_q(t,w)\ll w t\,L_*(t),\qquad
        L_*(t)=\left(\frac{\ln(3+t)}{\ln\ln(3+t)}\right)^3.}         \tag{11}
~~~

Here $q$ can depend on $w$ under the long-row convention. Under the individual-position convention **every** prime $q>n$ works. In the early range we have the stronger estimate

~~~math
       t\le c\sqrt q/L_*(n)
         \quad\Longrightarrow\quad
         N_q(t,w)\ll \frac{w^2}{\ln(1/w)}\,t .                        \tag{12}
~~~

The proof extends the [early-step argument](a-linear-count-of-early-slow-steps.md) to arbitrary masks by bounding the degree of their common factor after taking shifts.

If a slow mask exists use the lift above. For long rows exclude the at most one candidate prime dividing the degree $d$ of $\alpha$ before choosing in (6). For $q>n$ there is nothing to exclude. This ensures that

~~~math
                      b=\ln M(\alpha^q)\ge q h(n)\gg q/L_*(n).
~~~

In detail let $E=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. Since $E\mid d$ and $q\nmid d$, choose $j,l$ with $jE+lq=1$. The unit $`\beta=(N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^q)}\alpha)^j(\alpha^q)^l`$ satisfies $\beta^q=\alpha^q$ and generates $\mathbb Q(\alpha^q)$. Thus $b=q\ln M(\beta)$, as in the [norm calculation for (5)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit).

For each counted step choose a relation lattice $\Gamma$ of minimum slope on the given mask. Its slope is at most $v\le2w$ by (3), and every nonzero orthogonal quotient by a primitive sublattice has slope at most $v$, by subtracting the log determinant of the kernel. Encode $i=u+ea+qj$ by $Z^e T^j$ with $`0\le e<t`$. Divide by the common lowest power of $Z$, and write $r\le t$ for the actual occupied width in $Z$. The polynomials vanish at $(T,Z)=(\alpha^q,\alpha^a)$. Let $P$ be the gcd of the lattice vectors over $\mathbb Q(T)[Z]$, taken primitive over the Laurent integers in $T$, and write $`D_0=\deg_Z P`$.

Take the sum $`\Lambda_J`$ of the shifted lattices $Z^iT^l\Gamma$ for $0\le i\le r$ and $`0\le l<J`$. **Every** positive-rank orthogonal quotient of this sum still has slope at most $v$. Indeed project away the primitive kernel of the quotient. Adjoin each projected summand in turn. On projecting off the span already obtained, every new image comes from an orthogonal quotient of the original summand followed by a contraction of equal rank. All spans here are rational. The log determinant increases by at most $v$ times the increase of rank, since extra points in the previous span can only decrease its covolume.

Let $`m_J`$ be the number of coordinates used by this sum and $`k_J`$ its codimension there. Both extreme rows occur in $\Gamma$, so $`m_J=2rJ+O(1)`$ as $J\to\infty$ at fixed input. Divisibility by $P$ gives

~~~math
                    k_J\ge D_0 J-O(1).
~~~

Indeed the row vectors over $\mathbb Q(T)$ lie in the space of multiples of $P$ of degree below $2r$, of dimension $`2r-D_0`$. Project to that many coordinates preserving rank over $\mathbb Q(T)$, and use the time width $J+O(1)$ on each.

On the other hand, every active unit coordinate vector projects onto the span of $`\Lambda_J`$ with norm at least $e^{-v}$. Its coordinate functional is nonzero on the lattice and the rank-one quotient by its kernel has generator of length at most $e^v$ with nonzero integral coordinate. Thus the projections of the unit vectors onto the orthogonal complement have lengths at most $\sqrt{1-e^{-2v}}$. They generate a lattice with determinant at least $`1/\det\Lambda_J`$ by completing a basis of the saturation. Using $`k_J`$ independent projections gives

~~~math
       \tfrac12 k_J\ln(1/(1-e^{-2v}))
                \le\ln\det\Lambda_J\le v m_J,\qquad
       D_0\le D:=\frac{4vt}{\ln(1/(1-e^{-2v}))}.                    \tag{13}
~~~

In the range of (12) we have $b>2vt$ for large $n$. The [shifted gcd argument](nested-factors-and-shorter-progressions-of-rows.md#comparing-the-lists-at-a-common-center) gives $P(\alpha^q,\alpha^a)=0$. More explicitly, the $Z$-shifts span all multiples of $P$ of degree below $2r$ over $\mathbb Q(T)$ by the Bézout calculation there. If $P$ did not vanish, all quotients would vanish after specialization, dropping the rank of this space of shifted vectors by at least one. Project to $`2r-D_0`$ coordinates preserving rank before specialization. The integer rank there is at least $`(2r-D_0)J`$ by time shifts. Intersect with a coordinate line outside the specialized span. The resulting lattice on that line has rank at least $J-O(1)$ and log determinant at most $2rvJ+O(1)$ by integrality of the complementary projection. All its polynomials vanish at $\alpha^q$, contrary to the Jensen bound $b(J-O(1))$.

Choose a primitive irreducible factor of $P$ vanishing at the point. Its log measure on the two-torus is at most $v$ by echelon reduction and Jensen on the multiples in $\Gamma$. It is positive since a cyclotomic factor in a monomial vanishing there would require a nonzero $Z$-span at least $q$, as in [the factor bounds (3)](nested-factors-and-shorter-progressions-of-rows.md#comparing-the-lists-at-a-common-center). Its $Z$-degree is between one and $D$.

The [resultant comparison (6) and rational-line count (8)](a-linear-count-of-early-slow-steps.md#pairing-two-steps-by-a-resultant) use only these factor properties. They give $`N_q(t,w)\le36vD/\ln2`$ when

~~~math
                     b>2\sqrt q\, D v +D^2\ln2 .
~~~

This holds throughout (12) by $`b\gg q/L_*(n)`$ and $D\ll wt/\ln(1/w)$ on choosing the absolute $c$ small enough. This proves (12). In the complementary range $`t>c\sqrt q/L_*(n)`$ and $q>\sqrt n$ imply $t\ge n^{1/5}$ eventually, hence $`L_*(n)\ll L_*(t)`$. Now (7) proves (11).

For clarity, for the single prime $q>n$ put $`J_a=\infty`$ if (1) never holds at step $a$, and otherwise take the first such $t$. With $`0<z<1`$ and $X=(1-z)^{-1}$, (11) gives the Abel bound

~~~math
                      \sum_{a\ne0} z^{J_a}\ll w X L_*(X)             \tag{14}
~~~

for large $X$, with $z^\infty=0$. Extend $`N_q`$ constantly beyond $q$ and sum $`(1-z)\sum_{t\ge1}N_q(t,w)z^t`$, splitting at $X$ and then on dyadic intervals. The exponential tail dominates the growth of $`L_*`$.

Removing $`L_*(X)`$ for one fixed $w>0$ would prove uniform exponential growth. Indeed if growth fails, at a minimizing pair take $t=\lceil q s(n)/w\rceil$ for large $n$. Averaging over translates and padding give $`J_a\le t`$ for every step. With $q$ the first prime above $n$ we have $t=o(q)$ and $t\to\infty$ by the [all-prime growth bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime). Thus at $z=1-1/t$ the left side of (14) divided by $X$ is unbounded. Conversely under uniform growth a sufficiently small fixed $w$ excludes every mask at large $n$ by the covering bound. The logarithmic loss in (14) remains.