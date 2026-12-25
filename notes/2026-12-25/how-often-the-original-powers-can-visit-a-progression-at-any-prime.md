# How often the original powers can visit a progression at any prime

## Exponential growth from the fraction of visits

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ have multiplicative order at least $n$ in $\mathbb F_p^\times$. Write

~~~math
   A_m=\sum_{i=0}^{m-1}\{0,x^i\},\qquad S=\ln |A_n|,\quad
   s=S/n,\quad T=2S-\ln |A_{2n}|,\quad P=\ln p .
~~~

The loss $T$ on joining two adjacent words lies in $[0,S]$. Let

~~~math
    B=y+\sum_{a=1}^r g_a\{0,\ldots,L_a-1\}\subseteq\mathbb F_p,\qquad
    \eta=\frac1n\#\{0\le i\lt n:x^i\in B\}.
~~~

The $L_a$ are positive integers and all generators and the translate are arbitrary. Use the actual number of distinct elements $|B|$, allowing any repetitions in the presentation.

**Theorem.** For sufficiently small $s$, with absolute constants $c,C>0$,

~~~math
  \boxed{\displaystyle
    \eta\le\frac{\ln|B|}{P}+
       C\left(\frac{T}{n}+(r+1)\exp\big(-c s^{-1/3}\ln(1/s)\big)\right).}     \tag{1}
~~~

In particular, if $|B|\le p^\theta$ and the visit fraction is at least $\theta+\delta$ for some $0<\delta\le1$, then

~~~math
     \boxed{\displaystyle
     \frac{\ln |A_n|}n\gg
          \min\left\{\delta,\left(\frac{\ln(2+V)}{V}\right)^3\right\},
        \qquad V=\ln(2+(r+1)/\delta).}                                      \tag{2}
~~~

Indeed either $s\gg\delta$ by $T\le S$, or $s^{-1/3}\ln(1/s)\ll V$, which gives the other bound by monotonicity. Decreasing the implied constant covers rates above the cutoff. Thus for fixed rank and fixed positive excess of visits there is an absolute positive exponent depending only on these two parameters, at **every prime**. The [earlier density result](../2026-12-13/dense-visits-to-bounded-rank-progressions-force-exponential-binary-growth.md) allows smaller visit fractions outside an exceptional set of primes.

The same argument bounds [the probability of fitting a progression to a sparse sample](#sparse-samples-with-a-progression-chosen-after-sampling) and controls [digits on arbitrary subsets of positions](#the-largest-atom-for-larger-digits). The proof of (1) only needs the lattice argument through (8).

## A rank estimate at every price

Use $`D=\{0,\ldots,n-1\}`$ and let $I\subseteq D$ be arbitrary, with $\zeta=|I|/n$. For any finite set of sites $J$ write

~~~math
  f_J(b)=\sum_{i\in J} b_i x^i\bmod p,\qquad
  \Lambda_J=\ker(f_J\colon\mathbb Z^J\longrightarrow\mathbb F_p),
  \qquad
  B_J(v)=\min_{R\subseteq\Lambda_J}
       \{\ln\det R+v(|J|-\mathrm{rank}\,R)\}\quad(v\ge0).
~~~

Here $\det$ is covolume in the real span, with $\det 0=1$. Let $M_J(v)$ be the minimizer of greatest rank and $k_J(v)$ its codimension. An integer subscript denotes the first that many positions. The minimum is piecewise affine with right derivative $k_J(v)$. The full kernel has index $p$ on any nonempty set, so $B_J(v)\le P$. Adding sites cannot lower $B_J(v)$. Indeed intersect any trial lattice with the old coordinates. A rank drop by one gives a quotient of length at least one by integrality of the deleted coordinate. Otherwise the codimension drops by one.

We use the [nesting and shift properties of the minimizing spans](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). In particular a minimizing lattice embeds into the greatest-rank minimizer at any higher or equal price under any isometry carrying its kernel into the larger kernel. This applies to zero padding and to translation of all positions by the same integer.

Set $u=\ln\sqrt 2$, $\ell=\ln(1/s)$ and $k=k_n(u)$. Regard the rows of $M_n(u)$ as polynomials. Let $G$ be their primitive gcd with positive leading coefficient and $H=\ln M(G)$ its log Mahler measure. By the [two-block estimates (1) and (5)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree), $G$ is monic with unit constant term, $G(x)=0\bmod p$ and

~~~math
    1\le\deg G\le k,\qquad k\ell\ll S-nH\ll T,\qquad
                 0\lt H\lt s,\qquad B_n(u)\le nH+O(T).                          \tag{3}
~~~

For the last inequality use all fitting shifts of $G$ as a trial. Their excess log volume over $(n-\deg G)H$ is $O(T)$ by the cited bound on $E_G(n)$, since excess is nondecreasing by the monic leading term, Jensen and Parseval.

Every irreducible factor of $G$ vanishing at $x$ modulo $p$ is the minimal polynomial of a nontorsion unit. Let $`d_*`$ be the least of their degrees. The [degree bound for units](a-weighted-circle-bound-for-the-full-binary-count.md#an-explicit-correction-at-every-multiplier) gives, for some absolute $c_0>0$,

~~~math
        k\ge d_*\ge \exp(c_0 s^{-1/3}\ell).                               \tag{4}
~~~

Indeed the log measure of any such unit is at most $H<s$. Bounded degrees are excluded at small enough $s$ by finiteness at bounded measure. The lower estimate of order $(\ln\ln d/\ln d)^3$ then gives (4) by inversion.

Put $N=n+k+1$. We claim that for $v\ge u$,

~~~math
  \boxed{\displaystyle
   k_N(v)>0\quad\Longrightarrow\quad
     k_I(v)\ge \frac{\zeta}{1+k/n}\max\{k_N(v),d_*\},
             \qquad v\le P/d_* .}                                        \tag{5}
~~~

Fix such a price. On widths $n\le w\le N$ the minimizing spans are nonzero, since they contain the original $M_n(u)$ after padding. Their codimensions are nonincreasing, since each span and its shift lie in the next span and together gain at least one dimension. They start at most $k$. Thus for some $n\le w<N$ we have $k_w(v)=k_{w+1}(v)=d$ with $k_N(v)\le d\le k$. The optimizer at $w$ has log determinant at most $P-vd<P$. Its saturation index in the ambient integer group divides $p$ by primitivity in the kernel, so it is saturated.

By the [equal-codimension argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the span at $w$ consists of all fitting multiples of a primitive polynomial $F$ of degree $d$ with nonzero constant term. Saturation gives $F(x)=0\bmod p$. The padded original rows lie in that span, so $F\mid G$ and $`d\ge d_*`$. In particular $`v d_*\le v d\le P`$.

Modulo this span, any $d$ consecutive coordinate vectors are independent. A relation would require $F$ to divide a monomial times a nonzero polynomial of smaller degree. Partition the first $n$ sites into $\lceil n/d\rceil$ intervals of at most $d$ sites. One contains at least $|I|/\lceil n/d\rceil$ selected sites. Their images remain independent modulo the span of $M_I(v)$ by nesting into the width $w$ optimizer. This gives

~~~math
            k_I(v)\ge\frac{|I|}{\lceil n/d\rceil}
                       \ge\frac{\zeta d}{1+k/n}.
~~~

This proves (5). The width can change with the price. The mask is kept fixed throughout.

## Integrating up to saturation

The function $B_N$ is continuous and reaches $P$ by $`v_*=P/d_*`$, since (5) forces zero codimension at every higher price. By (3) and padding with $k+1$ free sites, $B_N(u)\le nH+O(T)$. On the other hand,

~~~math
                        B_I(u)\ge |I|H .                                 \tag{6}
~~~

Indeed every row of $M_I(u)$ after padding belongs to $M_n(u)$ and is divisible by $G$. Take an integer lattice basis in echelon form with increasing leading degrees. On projecting each row off its predecessors, it remains a real polynomial divisible by $G$ with its nonzero integer leading coefficient unchanged. Its coefficient norm is at least $e^H$ by Jensen and Parseval. The remaining codimension costs $u\ge H$ per position.

Integrating the right derivatives from $u$ to $`v_*`$ now gives

~~~math
    B_I(v_*)\ge |I|H+
        \frac{\zeta}{1+k/n}\big(P-B_N(u)\big)
            \ge \zeta P-O(T),                                           \tag{7}
~~~

since $kP/n\ll T$. More generally (5) implies for $u\le v_0\le v_1$,

~~~math
   B_I(v_1)-B_I(v_0)\ge\frac{\zeta}{1+k/n}
     \min\{d_*(v_1-v_0),\,P-B_N(v_0)\}.                                 \tag{8}
~~~

If the endpoint is before saturation integrate the constant $`d_*`$, and otherwise integrate $k_N$ up to saturation. In (7) the binary contribution (6) keeps the error proportional to the loss between adjacent blocks.

## Counting a progression by its actual size

Take $I$ to be the visit set, so $\zeta=\eta$. We can assume $I$ nonempty and $1\le r\le n$, adding a dummy generator for a singleton. Larger ranks give a trivial bound in (1) by (4) and decreasing $c$.

Use $V=\prod_a L_a$ and $D_0=\mathrm{diag}(1/L_a)$. Let $\Gamma$ be $D_0$ times the integer kernel of the parameter map $z\mapsto\sum_a g_a z_a$ modulo $p$. Set

~~~math
       C=\Gamma\cap[-1,1]^r,\quad U=\mathrm{span}_{\mathbb R} C,
       \quad \Gamma_U=\Gamma\cap U,\quad
       \Gamma_0=(D_0\mathbb Z^r)\cap U .
~~~

Taking differences with a fixed point in a largest parameter fiber gives $|C|\ge V/|B|$. The lattice $\Gamma_U$ has covering radius at most $r\sqrt r$ inside $U$ by rounding in a basis of the real space chosen from $C$. Disjoint Voronoi cells up to null sets around the points of $C$ fit in a ball of radius $(r+1)\sqrt r$ there. Hence

~~~math
          V\det\Gamma_U\le \exp(O(r\ln(2r)))|B| .                     \tag{9}
~~~

For each visit choose one parameter vector $z_i$ and form the map on coefficient vectors

~~~math
           A b=\left(\sum_{i\in I}b_i,\quad
                 \pi\sum_{i\in I}b_i D_0 z_i\right),
~~~

where $\pi$ is orthogonal projection off $U$. Its rank $a$ is at most $r+1$ and its columns have norm at most $\sqrt{r+1}$. The image of the integer lattice lies in $\mathbb Z\times\pi D_0\mathbb Z^r$, of covolume $1/(V\det\Gamma_0)$ by projection off the primitive sublattice $\Gamma_0$. The image has at least this covolume in its own span. Indeed extend any image lattice basis to full real rank using ambient generators of norm at most one. The enlarged list spans a full-rank sublattice.

By multiplying the covolumes of the integer kernel and image of $A$ one obtains the product of the $a$ nonzero singular values of $A$. This follows by extending an integer kernel basis to a unimodular basis and projecting off the kernel. Each singular value is at most $\sqrt{n(r+1)}$. Inside the integer kernel impose the further condition $\sum_i b_i D_0 z_i\in\Gamma_U$, costing index at most $[\Gamma_0:\Gamma_U]$. This gives a lattice of actual modular relations since the translate cancels. Its codimension is $a$ and its determinant is at most

~~~math
     (n(r+1))^{a/2}V\det\Gamma_0\,[\Gamma_0:\Gamma_U]
                 =(n(r+1))^{a/2} V\det\Gamma_U .
~~~

Testing in (7) and using (9) gives the more precise inequality

~~~math
     \boxed{\displaystyle
      \eta P\le\ln|B|+(r+1)P/d_*+O\big(T+(r+1)\ln(2n)\big).}           \tag{10}
~~~

Since $`n\ge d_*`$ and $\ln(2n)/P\ll n^{-1/2}$, (4) proves (1).

## A bound in terms of additive doubling

Take any nonempty $B\subseteq\mathbb F_p$ and define $\eta$ as before. If $\eta\ge \ln|B|/P+\delta$ with $\delta>0$, then (2) holds with

~~~math
             V=\ln(2+K/\delta),\qquad K=|B+B|/|B|.
~~~

In particular this gives the direct binary growth estimate

~~~math
  \frac1n\ln|A_n|\gg
     \left(\frac{\ln\ln(3K)}{\ln(3K)}\right)^3
     \quad\text{if }\{1,x,\ldots,x^{n-1}\}\subseteq B,\quad |B|\le\sqrt p .
~~~

To see this, [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2) place $B$ in a coset progression of rank $O(K^4\ln(2+K))$ with log size at most $\ln|B|+C_1 K^4\ln^2(2+K)$. If the increase allowed here is at most $\delta P/2$, the subgroup is trivial since the ambient group has prime order. Use (2) with excess $\delta/2$. Otherwise $P\ll K^4\ln^2(2+K)/\delta$ and $\ln n\ll V$. In the small rate case use (4) with $`d_*\le n`$ to get $s^{-1/3}\ell\ll V$ directly.

Consequently, along any sequence with $s\to0$, every set containing the whole power list with size at most $\sqrt p$ must have doubling at least $\exp(c_4 s^{-1/3}\ell)$ for an absolute $c_4>0$. The unrestricted problem requires ruling out such a sequence even when every containing set of the indicated size has this growth.

## Sparse samples with a progression chosen after sampling

The rank proof gives more when the selected sites have no special pattern. Fix $0<\delta<1$. For sufficiently small $s$ depending only on $\delta$ suppose

~~~math
      r+1\le c\delta\min\{d_*,n/\ln(2n)\}.
~~~

Choose $m$ different sites uniformly without replacement from the first $n$. For $m\ge C k/\delta$, with absolute constants and $c$ small enough, we have

~~~math
  \Pr\big(\text{some progression of rank at most }r
       \text{ and size at most }p^{1-\delta}
       \text{ contains all sampled powers}\big)
               \le \exp(-c\delta m).
~~~

Here $k\ll T/\ell$ as in (3). For instance this applies at any fixed rank and any fixed positive sampling density as $s$ tends to zero, even when that density is smaller than $1-\delta$.

To prove this use the finite family of monic divisors $F$ of $G$ with $F(x)=0\bmod p$. For $I$ the set of sampled sites put

~~~math
      \tau(I)=\min_F
          \frac{\dim_{\mathbb Q}\mathrm{span}\{X^i\bmod F:i\in I\}}
               {\deg F},
~~~

with $X$ the polynomial variable. There are at most $2^k$ possible $F$ by counting factors with multiplicity. In the proof of (5) the dimension on the selected coordinates modulo the plateau span is exactly the numerator for the corresponding $F$. Thus $k_I(v)\ge\tau(I) k_N(v)$ at every $v\ge u$. Integrating gives $`B_I(v_*)\ge\tau(I)(P-O(S))`$. The progression trial giving (10) applies to any subset of the visits. Under the displayed rank and size conditions it gives $`B_I(v_*)\le(1-3\delta/4)P`$, hence $\tau(I)\le1-\delta/2$ for sufficiently small $s$.

Fix one such divisor of degree $d$. Reveal the sampled sites in random order. While their remainder span has dimension at most $(1-\delta/2)d$, at most $\lceil n/d\rceil(1-\delta/2)d$ sites in the entire list belong to that span, by consecutive independence. This is at most $(1-\delta/3)n$ since $d\le k=o(n)$ uniformly as $s\to0$. All previously revealed sites are in the span. Thus each next site increases dimension with conditional probability at least $\delta/3$ until crossing the threshold. By coupling with independent uniform random numbers, the chance of never crossing is at most $\Pr(\mathrm{Bin}(m,\delta/3)\le d)$. For $m\ge C k/\delta$ the binomial lower tail is at most $\exp(-\delta m/24)$, and a union bound over $2^k$ polynomials gives the claim after increasing $C$. This count makes no union bound over the possible progressions.

## The largest atom for larger digits

There is a distributional version for the same power list. For an integer $j\ge1$ let $U$ have independent uniform digits from $0$ to $j-1$ on $I$. For all $I$ and $j$ at once,

~~~math
   \boxed{\displaystyle
      -\ln\max_y\Pr(f_I(U)=y)\ge
         \frac{\zeta}{1+k/n}\min\{d_*\ln j,\ P-C S\}
                                       -C S/\ell .}                     \tag{11}
~~~

In particular one alphabet $`j=\lceil p^{1/d_*}\rceil`$ gives at least $p^{\zeta-O(s)}$ distinct outputs on every mask of density $\zeta$. This conclusion concerns the enlarged alphabet. For $j=2$ the term $`d_*\ln 2`$ need not be comparable to $n$.

Here are the details of the comparison to (8). Put $\sigma=C_0\sqrt{\ell/s}$ with $C_0$ a sufficiently large absolute constant and $v_0=\ln\sigma$. Then $B_N(v_0)\ll S$ by (3), using the original optimizer and padding with $k+1$ sites. We prove

~~~math
     -\ln\max_y\Pr(f_I(U)=y)
       \ge B_I(\ln(j\sigma))-B_I(v_0)-O(S/\ell).                        \tag{12}
~~~

We use $`\Theta_L(t)=\sum_{z\in L}\exp(-\|z\|^2/(2t^2))`$. The [Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) from [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19) states that if every sublattice of $L$ has determinant at least one then

~~~math
       \ln\Theta_L(t)\le -\mathrm{rank}(L)\ln(1-e^{-c_1/t^2})
~~~

for an absolute $c_1>0$. By Poisson summation a translate has mass at most the centered mass. Thus splitting a lattice into a primitive part and its orthogonal quotient bounds its mass by the product of the two masses.

Write $m=|I|$. For $W\ge\sigma$ let $Q_W$ be the integer Gaussian on $\mathbb Z^I$ with weights proportional to $`\exp(-\|z\|^2/(2W^2))`$. Then

~~~math
         -\ln\Pr(f_I(Q_W)=0)=B_I(\ln W)+O(S/\ell).                       \tag{13}
~~~

To verify this put $M=M_I(\ln W)$, $M_0=M_I(\ell/2)$ and $a=k_I(\ln W)\le a_0=k_I(\ell/2)$. We have $M_0\subseteq M$ and $a_0\le 2B_I(\ell/2)/\ell\ll S/\ell$. The projection $\Delta$ of $\Lambda_I$ off $M$ has $\Delta/W$ weakly stable, meaning all its sublattice determinants are at least one. Likewise $`W M^*`$ and $`e^{\ell/2}M_0^*`$ are weakly stable, by the minimizing comparisons above applied to the orthogonal quotients.

Consequently $\ln\Theta_\Delta(W)\ll a$. To bound the dual mass project $`M^*`$ onto the span of $M_0$. Its image is $`M_0^*`$ since $M_0$ is primitive in $M$. The kernel has rank $a_0-a$ and is weakly stable after multiplication by $W$. So

~~~math
       \ln\Theta_{M^*}(1/(2\pi W))
                \ll a_0+n\exp(-c_2 W^2 e^{-\ell})\ll S/\ell .
~~~

Now $\Theta_M(W)\le\Theta_{\Lambda_I}(W)\le\Theta_M(W)\Theta_\Delta(W)$, and Poisson summation gives

~~~math
       \Theta_M(W)=\frac{(\sqrt{2\pi}W)^{m-a}}{\det M}
                             \Theta_{M^*}(1/(2\pi W)).
~~~

Dividing by $\Theta_{\mathbb Z^I}(W)$ gives (13), since the logarithm of the normalizing factor is $m\ln(\sqrt{2\pi}W)+O(n e^{-c_3 W^2})$.

Fix a fiber of the digit reading at $y$. For either sign the map $(b,z)\mapsto b\pm j z$ from this fiber times $\Lambda_I$ is injective, by reduction modulo $j$, and its image still reads $y$. Averaging the two Gaussian weights at scale $j\sigma$ gives at least

~~~math
       e^{-m/(2\sigma^2)}\exp(-\|z\|^2/(2\sigma^2))
~~~

by the arithmetic-geometric mean inequality. Also $j^m\Theta_{\mathbb Z^I}(\sigma)\ge\Theta_{\mathbb Z^I}(j\sigma)$ by Poisson summation. Summing and using maximality of the zero Gaussian fiber yields

~~~math
     \Pr(f_I(Q_{j\sigma})=0)
           \ge e^{-m/(2\sigma^2)}\Pr(f_I(U)=y)\Pr(f_I(Q_\sigma)=0).
~~~

Since $m/\sigma^2\ll S/\ell$, this proves (12) by (13), and (8) gives (11). The visit bound supplies a positive binary exponent under the excess condition in (2). It leaves the unrestricted binary exponent open.
