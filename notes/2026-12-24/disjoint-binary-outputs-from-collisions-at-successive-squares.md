# Disjoint binary outputs from collisions at successive squares

## Two ordinary counts determine the required number of extra positions

For an odd prime $p$ set $`n=\lceil\log_2p\rceil`$ and take $x$ of order at least $n$ modulo $p$. All subset sums are in the additive prime cycle. Write

~~~math
 A_j(z)=\sum_{i=0}^{j-1}\{0,z^i\},\quad A=A_n(x),\quad
 s=\frac{\ln |A|}{n},\quad k=\log_2\frac{|A+A|}{|A|},\qquad
 N=\left\lfloor n\exp(-\sqrt{\ln n\ln\ln n})\right\rfloor .
~~~

The logarithm defining $k$ is to base two. We give uniform estimates as $s\to0$ with **no fixed algebraic source**. Take any power of two $r=2^\ell\ge2$ with $u=rs\le c$ for a sufficiently small absolute constant $c$, and any positive integer $L$. In particular the number of outputs can grow proportionally to $1/s$.

For $1\le w\le N$ use $n-w$ input sites. Ask for $r$ disjoint sets $`J_a`$ of output sites in $[0,n)$, centers $`y_a`$ and **one** set $`\mathcal C\subseteq\mathbb F_p^\times`$ of at least $\exp(ws/2)$ multipliers. For each $a$ and every array of integers satisfying $`\sum_{c'\in\mathcal C}|e_{c',i}|\le L`$ at each site, require

~~~math
 \boxed{\displaystyle
 \#\left\{B\subseteq J_a:
       \sum_{j\in B}x^j=y_a+
          \sum_{i=0}^{n-w-1}\sum_{c'\in\mathcal C} e_{c',i}c'x^i\right\}
       \ \ge\ 2^{|J_a|}e^{-|J_a|(u+u^{3/2})}.}                        \tag{1}
~~~

Thus even at $L=1$ the sign and the multiplier are chosen independently at every input position. Let $W$ be the minimum such $w$, capped at $N$ (use $N$ if no choice works). Define $`W_{\rm bits}`$ in the same way with the following prescribed sets.

**How to choose the sites.** At step $i=0,1,\ldots$ take $z=x^{2^i}$, $v=\lfloor n/2^{i+1}\rfloor$ and $`B=A_v(z^2)`$. Mark the digit $i$ exactly when

~~~math
                         |B+zB|\lt |B|^2 .                            \tag{2}
~~~

Stop at the $`\ell`$th mark. Use the $r$ possible assignments of those marked binary digits of the **exponent** as the sets $`J_a`$. If $v$ reaches zero first, use the cap. Both counts in (2) are ordinary binary counts, since $`B+zB=A_{2v}(z)`$.

**Theorem.** Uniformly in these inputs,

~~~math
 \boxed{\displaystyle
       W\ \asymp\ W_{\rm bits}\ \asymp
              \ \min\left\{N,\frac{k}{s}\ln(2kL)\right\}.}              \tag{3}
~~~

In fact, with an absolute $C$,

~~~math
 \begin{aligned}
 \min\left\{N,(1-o(1))\frac{k}{s}(\ln k+2\ln L)\right\}
      &\le W\le W_{\rm bits}
      \\ &\le\min\left\{N,\frac{k}{s}
                 \left((2+o(1))\ln L+C\ln(2k)\right)\right\}.
 \end{aligned} \tag{4}
~~~

The same lower bound holds when each requested sum needs only **one** representation. In the upper bound one may replace $u+u^{3/2}$ in (1) by $`u+C_1u^2\ln^3(1/u)`$ with an absolute $`C_1`$. Take $c$ small enough for this to be a stronger requirement. If $\ln L/\ln(2k)\to\infty$, (4) determines both capped widths up to relative error $o(1)$.

The cap keeps the estimate within the range where the ordinary doubling count identifies the degree of a lift. It does not assert existence of the sets at the cap. We will prove a separate construction for *every* sufficiently large width within the range. The proof of the upper bound works at the original prime, including when squaring repeatedly drops the field degree.

## What a small doubling ratio gives

In either of the following situations we have $k\ll N$.

* If the upper estimate in (4) is smaller than the cap, this follows directly. For $s$ small we have $`2|A|-1\le |A+A|`$ by Cauchy–Davenport and $`|A|\ge n`$, so $k$ is bounded away from zero.
* If two disjoint masks work even without multiplicities at some $w\le N$, fix one nonzero multiplier. Adding the two inclusions puts a translate of its multiple of $`A_{n-w}(x)+A_{n-w}(x)`$ inside $A$. The remaining $w$ positions in $A+A$ have ternary digits. Hence $`k\le w\log_2 3`$.

Whenever $k\ll N$, the [degree bound (3)](../2026-12-23/a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#a-degree-bound-for-a-small-part-of-one-row) applied to all of $A$ gives a nontorsion unit $\alpha$ of degree $d\ll k$ reducing to $x$. With $H=\ln M(\alpha)$,

~~~math
                nH\le ns\le nH+d\ln(8n).
~~~

Indeed $N=o(n/(\ln n)^B)$ for every fixed $B$. We have $H\to0$, hence $d\to\infty$ by finiteness at bounded degree, and $1/H\ll\ln^3(2d)$ by the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). In particular for every fixed $B$,

~~~math
           H/s=1+o((\ln n)^{-B}),\qquad d=(1+o(1))k.                 \tag{5}
~~~

For the second assertion use [binary doubling at every decay rate (1)](../2026-12-23/rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#the-estimate) with $T=\tfrac14\sqrt{\ln d\ln\ln d}$. We have $n\ge d e^{2T}$, and $\max(1,\sqrt{H\ln d\ln\ln d})=o(T)$. All binary and ternary comparisons agree at $\alpha$ and $x$ since $(4n)^d e^{nH}\lt p$. These arguments also show $k\to\infty$ as $s\to0$, even when one does not initially assume $k\ll N$, by excluding any bounded subsequence.

## Necessity for arbitrary disjoint outputs

Suppose some $w\le N$ works, keeping the size constraint but dropping the multiplicity constraint. Write $m=n-w$. Each output lifts using its actual powers of $\alpha$. For each letter the changes at successive input positions are scalar multiples by $\alpha$ of the change at zero, independent of other choices and of the output set. Indeed comparing two differences, with one optionally shifted by one power, uses the same norm bound as above. All letters lift to nonzero algebraic integers. The count for the lifted alphabet is unchanged.

At an embedding of modulus $`R=|\sigma\alpha|`$, use both signs of a single letter $c'$ at each position. Integrate projected widths over planar directions and sum over the $r$ disjoint sets. This gives

~~~math
  2r|\sigma c'|\sum_{i\lt m}R^i\le\sum_{j\lt n}R^j
   \le\frac nm\max(1,R)^w\sum_{i\lt m}R^i .
~~~

Taking products gives $wH\ge d\ln(2rm/n)$. Consequently $`\ln(1+|\mathcal C|)\ge ws/2\gg d`$. Apply the [packing estimate (3)](packing-independent-multipliers-on-disjoint-masks.md#an-upper-bound-with-no-lattice-density-assumption) to this lift. Its proof needs only the stated norm comparison, $H$ small and $d\le m$ here. Dropping the nonnegative index cost and using its shell entropy bound gives

~~~math
  ws\ge wH\ge d\ln(rL)+ws/2+(d/2)\ln d-O(d\ln\ln(3d)).
~~~

This proves the first inequality of (4) by (5).

## Selecting the digits by collisions

Assume $k\ll N$ and use (5). Write $`F_i=\mathbb Q(\alpha^{2^i})`$. Every step has $`[F_i:F_{i+1}]\in\{1,2\}`$. We claim that until the stopping time the test (2) marks precisely the steps with index **one**.

Temporarily mark by fields. Stop after the $`\ell`$th step of index one, having taken $b$ steps. This happens since at most $`\log_2 d`$ steps can have index two. Write

~~~math
        B=2^b,\quad F=F_0,\quad K=F_b,\quad
        t=[F:K],\qquad B=rt,\qquad
        \beta=\alpha^B,\quad D=[K:\mathbb Q]=d/t,\quad h=rH.
~~~

The log measure of $\beta$ is $h$, since raising the roots to the power $B$ repeats each new root $t$ times. Likewise with $`\theta_i=\alpha^{2^i}`$ and $`t_i=[F:F_i]`$, its degree is $`d_i=d/t_i`$ and its log measure is $`h_i=2^i H/t_i\le h`$. In particular $B\le rd\ll d\ln^3(2d)=o(n)$.

At index two the sets of coefficients of $1$ and $`\theta_i`$ over $`F_{i+1}`$ add injectively, and all the relevant binary comparisons survive reduction. At index one we have $`h_{i+1}=2h_i`$. The [ordinary growth estimate (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $`\ln |A_v(\theta_{i+1})|\ge 2v h_i`$. On the other hand

~~~math
        \ln |A_{2v}(\theta_i)|\le 2v h_i+d_i\ln(8n)
                               \lt 4v h_i .
~~~

For the first bound enclose the readings in their embedding box with a power-basis cell, as in the [box estimate](../2026-12-23/a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#choosing-the-length-and-returning-to-the-prime). For the strict inequality use $`v h_i/d_i\gg nH/d\gg\ln n`$ uniformly. This proves (2) exactly at the specified steps. All comparisons were on powers of $\alpha$ of exponent below $n$.

Let $T$ consist of the integers in $[0,B)$ whose ones occur only at unmarked digits. Let $a$ run over the $r$ integers with ones only at marked digits. Thus each residue has a unique expression $a+v$ with $v\in T$, and $`|T|=t`$. For **every** $a$ the powers $\alpha^u$ for $u\in a+T$ form a basis of $F$ over $K$. More precisely, with $`\mathop{\mathrm{Tr}}=\mathop{\mathrm{Tr}}_{F/K}`$,

~~~math
    \mathop{\mathrm{Tr}}(\alpha^{u-u'})=t\,\mathbf 1_{\{u=u'\}},
    \qquad t z=\sum_{u\in a+T}\alpha^u\mathop{\mathrm{Tr}}(\alpha^{-u}z)
                       \quad(z\in F).                                \tag{6}
~~~

For distinct $u,u'$ the least differing bit $i$ is unmarked. Their difference is an odd multiple of $2^i$. The nontrivial automorphism of $`F_i/F_{i+1}`$ negates $`\theta_i`$, so the trace of that power vanishes by transitivity. This proves both identities by duality. It avoids any division by an ill-conditioned interpolation matrix.

## Two widths for one polynomial

Let $P$ be the minimal polynomial of $\beta$. For a monic integral polynomial $G$ write $`T_G(j)`$ for the lattice of its integral multiples in $j$ coefficient positions and $`f_G(j)`$ for the log covolume in its span. Choose a sufficiently large absolute $`C_2`$ and set

~~~math
     U_0=\lceil C_2 D\ln(2d)/h\rceil,\qquad
     U_1=\lceil C_2 D\ln(2d)/h^2\rceil .
~~~

Use the [finite choice of a multiple (7)–(8)](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#choosing-a-multiple-at-a-finite-width) twice with penalty $2h$ and the two widths $`U_i`$. In that choice take the terminal width parameter $`2U_i`$ each time, so the excess is $`O(D\ln(2U_i))=O(D\ln(2d))`$ for fixed $`C_2`$. Its dependence on $`C_2`$ is at most logarithmic. This gives $`j_i\in[U_i,2U_i)`$ and monic multiples $`Q_i`$ with unit ends and $`D_i=\deg Q_i\le j_i/2`$. We have $`P\mid Q_1\mid Q_0`$ by nesting at the same penalty. The comparison with $P$ gives

~~~math
        f_{Q_i}(j_i)+2h(D_i-D)
            \le (j_i-D)h+O(D\ln(2U_i)).                            \tag{7}
~~~

Thus $`P^2\nmid Q_0`$, since $`f_{Q_0}(j_0)\ge(j_0-D_0)\ln M(Q_0)`$ by orthogonalizing shifts and using Jensen and Parseval. Also

~~~math
             f_{Q_1}(l)\le l(h+O(h^2))\qquad(l\ge j_1).              \tag{8}
~~~

Indeed the successive log increments are nonincreasing by shifting the preceding orthogonalization trial. By (7) the average of the first $`j_1-D_1`$ increments is at most $h+O(h^2)$. The dual determinant and increment hypotheses (1) of the finite rounding estimate hold at $`j_1`$ for $`Q_1`$.

We need a short real polynomial with prescribed integrality properties. Project $`T_{Q_0}(j_0)`$ orthogonally off the real span of $`T_{P Q_0}(j_0)`$. The image is a rank-$`D`$ lattice by monic division. Its log covolume is at most

~~~math
    f_{Q_0}(j_0)-(j_0-D_0-D)(\ln M(Q_0)+h)
                   \le -(j_0-D_0-D)h+O(D\ln(2U_0)).
~~~

The first inequality again uses orthogonalization, and the second uses (7) and $`\ln M(Q_0)\ge h`$. Minkowski therefore gives a nonzero projected vector $G$ with $`\|G\|_2\le(2d)^{-100}`$ by taking $`C_2`$ large enough. In particular

~~~math
       G=Q_0(G_0+P G_1),\qquad G_0\in\mathbb Z[X],\quad
       G_1\in\mathbb R[X],\qquad c_*=G'(\beta)\ne0.                  \tag{9}
~~~

Indeed $`P\nmid G_0`$ by perpendicularity and $`P^2\nmid Q_0`$. This is the [projected multiplier argument (6)](one-scalar-for-every-length-with-nearly-linear-padding.md#one-small-projected-polynomial). The first width will be charged against the extra positions. The longer width is used only to count representations of the same readings modulo $`Q_1`$.

## An alphabet common to all the sets

We show that whenever $k\ll N$, $1\le w\le N$ and

~~~math
                   wH\ge d\ln L+C_3 d\ln(2d),                        \tag{10}
~~~

the prescribed sets admit common independent multipliers satisfying (1), apart from the size requirement which we replace by the explicit lower bound

~~~math
                    \ln|\mathcal C|\ge wH-d\ln L-C_4 d\ln(2d).       \tag{11}
~~~

The constants are absolute, with $`C_3`$ sufficiently large compared with $`C_4`$.

Put $m=n-w$, $`l_0=\lceil m/B\rceil`$, $l=\lfloor n/B\rfloor$ and $`q=l-l_0-j_0-D`$. Then $q\ge0$ by (10), since $`B j_0 H=O(d\ln(2d))`$ and $BDH=dh$. Choose $D$ positions among the first $q+D$ powers of $\beta$ with absolute determinant at least $2^{-D}e^{qh}$ in the integral power basis. Indeed multiplication by $\beta^q$ has some exterior power with spectral radius $e^{qh}$, by selecting all expanding conjugates. The maximum row sum bounds that radius, so one minor has modulus at least $2^{-D}e^{qh}$. Complete it by identity columns.

Consider the parallelepiped on those positions with coefficients in $[-1/(2DL),1/(2DL)]$. Average the integer point count over translations modulo $\mathbb Z^D$, then subtract one of the points in a translate attaining at least the average. This gives a set $\mathcal V\subseteq\mathbb Z[\beta]$ containing zero and satisfying

~~~math
       |\mathcal V|\ge e^{qh}(2DL)^{-D}.
~~~

Each member $v$ has a real polynomial representative $`R_v`$ on those **same** positions, with coefficients bounded by $1/(DL)$ in absolute value. Representatives here are in the real quotient by $P$, so the equality holds simultaneously at all conjugates.

Take all nonzero letters

~~~math
        c'=t c_*\sum_{\nu\in T}\alpha^\nu v_\nu,
              \qquad (v_\nu)_{\nu\in T}\in\mathcal V^T.               \tag{12}
~~~

By (6) these are distinct. Before removing zero their log count is at least
$tqh-d\ln(2DL)\ge wH-d\ln L-O(d\ln(2d))$,
since $t h=B H$. This proves (11) in characteristic zero.

To put every choice into every output, fix a residue $u'\in a+T$ and write an input site as $Bi+j$, $0\le j\lt B$. Each basis letter in (12) contributes in that coordinate by (6) with relative trace

~~~math
            \xi=\mathop{\mathrm{Tr}}(\alpha^{j+\nu-u'})\in\mathbb Z_K ,
~~~

where $`\mathbb Z_K`$ denotes the ring of integers of $K$. All conjugates of $\xi$ have modulus at most $t e^{2h}$, since the absolute exponent is at most $2B$ and both $\beta$ and its inverse have measure $e^h$. With $\sigma$ running over embeddings of $K$, define

~~~math
       U_\xi(X)=\sum_{\sigma}\sigma(\xi)\frac{G(X)}{X-\sigma\beta}.
~~~

We have

~~~math
   U_\xi(\beta)=c_*\xi,\qquad P U_\xi\equiv0\bmod Q_0,\qquad
          U_\xi\bmod Q_0\text{ is integral}.                         \tag{13}
~~~

Indeed $`W_\xi=\sum_\sigma\sigma(\xi)P(X)/(X-\sigma\beta)`$ has integer coefficients by taking absolute traces of algebraic integers. Thus $`U_\xi=(Q_0/P)(G_0+P G_1)W_\xi`$, which proves the congruences. Evaluation follows from the simple roots of $P$. Consequently $`R_v U_\xi`$ too has integral remainder modulo $`Q_0`$ by replacing $`R_v`$ by an integer representative modulo $P$. All these properties persist modulo $`Q_1`$.

Every coefficient of $G(X)/(X-z)$ at a root of $P$ is bounded by $`\|G\|_1`$ by synthetic division starting at the leading end for $`|z|\le1`$, or the constant end for $`|z|>1`$. Thus

~~~math
           \|U_\xi\|_1\le D t e^{2h} j_0^{3/2}\|G\|_2,\qquad
           B t\max_\xi\|U_\xi\|_1\le h/10.                          \tag{14}
~~~

Here $B\ll d\ln^3(2d)$, $`j_0\ll d\ln^4(2d)`$ and $1/h\ll\ln^3(2d)$.

In the output residue $u'$ the polynomial needed for the chosen array is

~~~math
 \sum_{i=0}^{l_0-1}\sum_{j=0}^{B-1}\sum_{\nu\in T}
       X^i U_{\mathop{\mathrm{Tr}}(\alpha^{j+\nu-u'})}(X)
                  \sum_{c'}e_{c',Bi+j}R_{v_\nu(c')}(X),               \tag{15}
~~~

padding unused inputs by zeros. Its degree is below $l$. Each inner sum uses only the common $D$ positions and each coefficient has modulus at most $1/D$. For a fixed $j,\nu$ and any one of those positions the sum over $i$ costs at most $`\|U_\xi\|_1/D`$ in any coefficient of (15). The whole polynomial therefore has sup norm at most $h/10$ by (14) and is integral modulo $`Q_1`$. Evaluating (15) at $\beta$, multiplying by $\alpha^{u'}$ and summing over $u'\in a+T$ gives exactly the input sum by (6) and (12). This computation uses the same letters for all $a$.

## Counting representations on all the residues

Each residue $u'\in a+T$ has length $`l'\in\{l,l+1\}`$ among the $n$ sites. Since $n/d$ dominates every fixed power of $\ln n$ and $B D=rd$, we have

~~~math
                      l\gg j_1/h^2
~~~

with ratio tending to infinity. We choose one center at each length simultaneously for **all** polynomials (15). Use the remainder columns of the first $l'$ powers of $X$ modulo $`Q_1`$, and denote their half sum by $\mu$. There is an integer remainder $y$ whose difference from $\mu$ has a real representative supported on the first $`2j_1+1`$ sites of sup norm $O(\sqrt h)$. Indeed, apply the [projected cell bound (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) on just that block at penalty $2h$. Its sup norm estimate is $\pi\sqrt{4h}$. The projected cell covers every coset including that of the full midpoint.

Adding $y$ to (15) now gives an integer remainder represented in real bit coordinates by $`(1+v_i)/2`$, where

~~~math
           \max |v_i|\le 0.01,\qquad
           \sum_i v_i^2\ll h j_1+l'h^2\ll l'h^2 .
~~~

Use (8) and the [finite entropy estimate (3)](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#the-finite-estimate). There are at least

~~~math
           \exp\left(l'\left(\ln2-h-C h^2\ln^3(1/h)\right)\right)
~~~

distinct binary words with this remainder modulo $`Q_1`$. They all give the required reading at $\beta$. Take the sum of the centers evaluated at $\beta$ with weights $\alpha^{u'}$ as the center for $`J_a`$. Multiplying the counts over the $t$ disjoint residues gives the asserted strengthened version of (1), since $h\le u=rs$ and the loss function is increasing for small arguments.

Every letter is the difference of two outputs, using zero and one singleton. It stays nonzero on reduction and all letters remain distinct by the norm bound for differences of differences. The output words are still different words after reduction. This proves (10)–(11) at the original prime.

Finally take

~~~math
          w=\left\lceil\frac{2d\ln L+C_5 d\ln(2d)}{2H-s}\right\rceil
~~~

with a sufficiently large absolute $`C_5`$. If $w\le N$, then (10) holds and (11) gives $`\ln|\mathcal C|\ge ws/2`$. Otherwise use the cap. Substitution of (5) proves (4), including uniformity of the coefficient of $\ln L$ for arbitrary $L$.

## What remains for exponential growth

Here is one concrete test with a fixed number of output sets. Fix $w=\lceil\sqrt n\rceil$, $L=1$ and use **only** the sets prescribed by (2). In this test require $\exp(ws/2)$ multipliers and the literal right side of (1), even for large $u$. If the digit procedure fails to find the required marks, regard the construction as absent.

Uniform exponential growth is equivalent to the following exclusion. For some fixed power of two $r\ge2$, at every sufficiently large prime in a density-one set, no $x$ of order at least $n$ admits this construction. One may restrict further to $`\sqrt p\lt\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$.

Indeed under uniform growth $s\ge\kappa>0$, choose $r$ with $r\kappa>\ln2$. In the shortest output at most $2^{n/r}$ different readings are available, whereas even one letter requires at least $`|A_{n-w}(x)|\ge e^{n\kappa}2^{-w}`$. Conversely, failure gives [nontorsion units of arbitrarily small positive log measure](one-scalar-for-every-length-with-nearly-linear-padding.md#the-equivalence-with-growth-in-a-prime-cycle). For each proposed $r$ take one fixed such unit with $rH$ sufficiently small. The [fixed-source reductions](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-fixed-power-gain-for-each-algebraic-source) occur at a positive proportion of primes in every sufficiently large dyadic interval with the restricted order. On them $H\le s\le H+d\ln(8n)/n$ by the ordinary estimate and norm comparison. The proof from (6) through (15) uses only these comparisons, $rH$ sufficiently small, and enough room at the stated widths. For clarity, choose $d$ large enough for (14), which is possible by finiteness at bounded degree. For fixed data the proof of (2) by field degrees applies for large $n$, $`l h^2/j_1`$ tends to infinity, and $wH$ eventually exceeds every fixed multiple of $d\ln(2d)$. Thus (11) supplies the required number, contradicting the exclusion.

The exclusion is open. The quantitative new constraint is local to each prime. Along **any** sequence with $s\to0$, the very same $x$ has the construction at $w=\lceil\sqrt n\rceil$ whenever $k\ln(2k)\le c' s\sqrt n$ for a sufficiently small absolute $c'$. If the construction exists, then $k\ln k\le(1+o(1))s\sqrt n$. These follow from (10)–(11) and the necessity proof respectively. There is no change of prime in these two implications.
