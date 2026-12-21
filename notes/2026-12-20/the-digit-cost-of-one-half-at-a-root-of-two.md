# The digit cost of one half at a root of two

Here is a sequence of finite cyclic group problems with two possible outcomes. In one case nine signed copies suffice at every index. In the other case the number of copies grows exponentially at a well-defined rate, even for one residue. The rate singles out the largest absolute logarithmic height below a cutoff on the **total** log measure.

## The finite test

Fix an integer $L\ge68$ and put $u=(\ln 2)/L$. For each positive integer $t$ use the following finite list of inputs.

~~~math
 \begin{gathered}
  2t\le r\le t(t+1),\qquad m=r-t,\qquad
  q\ge3\ \text{odd},\qquad q^L\le 2^m,
                  \\ x\in\mathbb Z/q\mathbb Z,\qquad x^r=2 .
 \end{gathered}
~~~

Write $A_m$ for the ordinary subset sums of $1,x,\ldots,x^{m-1}$. For each input let $k$ be the least positive integer for which

~~~math
                   1/2\in kA_m-kA_m.
~~~

Thus we seek one word $W$ of length $m$ with integer digits of absolute value at most $k$ and $2W(x)=1$. Let $K_L(t)$ be the largest such minimum on the list. Define $J_L(t)$ by requiring all residues instead. Set empty maxima equal to one.

For an algebraic unit $\alpha$ let $d_\alpha$ be its degree and $H_\alpha$ the log Mahler measure of its minimal polynomial. Write

~~~math
   \sigma_L=\sup\big(\{0\}\cup
      \{H_\alpha/d_\alpha:0\lt H_\alpha\lt u\}\big).
~~~

**Theorem.** At every index,

~~~math
   1\le K_L(t)\le J_L(t)
        \le 3\pi\exp(2u+t\sigma_L)\lt 10\exp(t\sigma_L).             \tag{1}
~~~

The limits exist and satisfy

~~~math
 \boxed{\displaystyle
     \lim_{t\to\infty}\frac{\ln K_L(t)}t
      =\lim_{t\to\infty}\frac{\ln J_L(t)}t=\sigma_L .}                \tag{2}
~~~

Both limits are unchanged if the list only permits prime $r$. In (1) one can drop the upper bound on $r$ entirely.

In particular, for one fixed $L$, a subexponential digit bound for one half along **any unbounded subsequence** forces $J_L(t)\le9$ for every $t$. The converse is immediate. The open question is whether this occurs for some $L$. This is equivalent to the positive gap and hence to [uniform exponential growth for ordinary binary sums at prime moduli](linear-additive-dimension-in-an-ordinary-power-window.md).

## An upper bound for every residue

Fix an input, put $b=\ln q$ and take $\lambda=\ln3+2u+t\sigma_L$. The lattice $\Lambda_j$ of relations of length $j$ has index $q$ for every $j\ge1$ because the first power is one. Minimize

~~~math
 B(j)=\min_{N\subseteq\Lambda_j}
    \left(\ln\det N+(j-\mathop{\mathrm{rank}}N)\lambda\right)
~~~

over sublattices, using covolumes in their spans and $\det 0=1$. We show $B(m)=b$. This suffices by the [cube covering estimate](five-copies-and-one-residue-in-every-prime-cycle.md#the-covering-estimate) from [Letwin, Reis and Rothvoss, Theorem 4.1](https://hexagonmath.org/pdf/2612.01564v1#page=12). Indeed, every rank-$`s`$ sublattice of the dual has determinant at least $e^{-s\lambda}$. To see this, intersect $\Lambda_m$ with the perpendicular space to the dual sublattice. The determinant of this intersection is $q$ times the determinant of the saturated dual sublattice, by orthogonal projection and duality. Apply the minimizing inequality. The resulting sup norm covering radius is at most $\pi e^\lambda$. Subtract a lattice point from any integer representative of the desired residue.

Suppose $B(m)\lt b$. The [last equal pair argument and index formula (5)](deleting-one-short-interval-from-a-prime-cycle.md#the-shorter-interval-under-a-measure-bound) give a primitive integral polynomial $F$ of degree $D\ge1$ with nonzero constant term such that, for $h=\ln M(F)$,

~~~math
       (m-2D)h+D\lambda
          \lt \ln\gcd(q,F(x))\le b .                                 \tag{3}
~~~

Here is why that argument applies. The costs are nondecreasing in the width by intersecting with the zero last coordinate. For $\lceil m/2\rceil\le j\le m$, the greatest-rank minimizers have positive codimension at most $b/\lambda\le mu/\lambda\lt m/10$. The first and last zero paddings both preserve relations and can also be undone, since $x$ is a unit. By the [minimizing span comparison](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), both padded spans lie in the next span, so codimensions are nonincreasing. There is an equal consecutive pair since $m\ge L\log_2 3$. At the last such pair $w,w+1$ with codimension $D$ we have $w\ge m-D$. The saturated integer span at $w$ has basis the $w-D$ fitting shifts of $F$. Its image has order $q/\gcd(q,F(x))$, since the first shift alone generates that subgroup. The minimizer is the intersection with the kernel. Its log determinant is therefore at least $(w-D)h+\ln(q/\gcd(q,F(x)))$, by Gram–Schmidt and Jensen for the shifts. This proves (3).

Since $\lambda>2u$ and $b\le mu$, (3) forces $h\lt u$. Thus $F$ is monic up to sign with constant term $\pm1$, and factoring it gives $h\le D\sigma_L$, with zero contribution from cyclotomic factors. Now use the special congruence. The gcd in (3) divides the resultant with $T^r-2$, which is nonzero because the roots of $F$ are units. The product over roots gives

~~~math
       \ln\gcd(q,F(x))\le
       \ln|\mathop{\mathrm{Res}}(F,T^r-2)|\le rh+D\ln 3 .
~~~

Subtraction in (3) gives $D(\lambda-\ln3-2h)\lt th$. This contradicts the choice of $\lambda$ and proves (1).

## The lower bound for just one residue

Fix a unit with $0\lt H=H_\alpha\lt u$, degree $d$ and minimal polynomial $P$. Choose a fixed integer $C\ge2$ with $(1-1/C)u>H$. At each large $t$ choose a prime $Ct\le r\le2Ct$. By the [scalar modulus theorem](../2026-12-14/one-odd-cyclic-modulus-preserving-every-binary-equality.md#why-the-scalar-modulus-retains-the-norm), there is an odd $q$ and a common root $x$ of $P$ and $T^r-2$ modulo $q$ with

~~~math
                         \ln q=rH+o_P(r).
~~~

This is the only use of the [Corvaja–Zannier estimate, Proposition 2](https://arxiv.org/pdf/math/0311030#page=7). Our choice of $C$ ensures $q^L\le2^{r-t}$ eventually. Also $r\le t(t+1)$ eventually.

If $2W(x)=1$ for a word of length $m$ and digit bound $k$, then $q$ divides the norm of $2W(\alpha)-1$. That integer is nonzero since $1/2$ is not an algebraic integer. At a conjugate $z$ the corresponding absolute value is at most $(2mk+1)\max(1,|z|)^m$. Hence

~~~math
               rH+o_P(r)\le mH+d\ln(2mk+1).
~~~

As $r=O_P(t)$, this forces $\ln k\ge tH/d-o_P(t)$. Taking the supremum proves (2), including the case $\sigma_L=0$ by (1).

## A single exponent and a single binary mask

For a test of positivity we can fix $r=2t$ for every $t$. Write $B_L(t)$ for $K_L(t)$ with this restriction. Then

~~~math
   \sigma_{2L}\le\liminf_{t\to\infty}\frac{\ln B_L(t)}t
      \le\limsup_{t\to\infty}\frac{\ln B_L(t)}t\le\sigma_L.            \tag{4}
~~~

Indeed start with any $0\lt H\lt u/2$. Use the [product over each class of conjugates with torsion quotients](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness). These products form one Galois orbit of units, have no torsion quotients between distinct elements and preserve $H$ while weakly decreasing the degree. The scalar modulus theorem now applies for **all** $r=2t$. We have $2tH+o(t)\lt tu$ and the proof above gives (4).

For $b\ge1$ the ordinary binary sum on the mask

~~~math
               I(t,b)=\bigcup_{j=0}^{b-1}[2jt,2jt+t)\cap\mathbb Z
~~~

has exactly the same image as $(2^b-1)A_t$, since $x^{2t}=2$. The signed difference of two such sums realizes all digits from $-(2^b-1)$ to $2^b-1$. Thus the least number of blocks needed uniformly for one half is $\lceil\log_2(B_L(t)+1)\rceil$.

It suffices to prove **sublinear growth of this number along one unbounded subsequence** at one $L$. For example, one can restrict to $t=2^j$. Conversely, a positive gap gives four blocks at every $t$ for some $L$, even for reaching all residues by differences. This argument permits composite odd $q$ throughout.

## Two equal blocks anywhere in the word

There is a version in which all $r$ positions are available, the block locations are arbitrary and the repeated digits can be nonzero. Put

~~~math
                         h_r=2\lceil\log_2(r+1)\rceil .
~~~

Ask for a word $W$ with $2^{h_r}W(x)=1$ and **any two equal contiguous blocks of length** $t$. They can overlap. Let $R_L(t)$ be the worst minimum digit bound, again taking empty maxima to be one. Then

~~~math
                \lim_{t\to\infty}t^{-1}\ln R_L(t)=\sigma_L.           \tag{5}
~~~

For the upper bound, use (1) to represent $2^{-h_r}$ in the first $r-t-1$ positions and append $t+1$ zeroes. Here the size assumption is still $\ln q\le mu$. At width $m-1$ take $\lambda'=\ln3+3u+(t+1)\sigma_L$. The argument of (3) applies unchanged with $m-1$ in place of $m$, since $m\ge L\log_2 3$ and $mu/\lambda'\lt(m-1)/10$. If $h\ge u$ its left side is at least $(m-1)u+D(\lambda'-2u)>mu$. Thus $h\lt u$ and the same resultant argument gives the contradiction $D(\lambda'-\ln3-2h)\lt(t+1)h$. This bounds $R_L(t)$ by $\pi e^{\lambda'}$.

For the lower bound fix the same unit and inputs as before. Denote the two block starts by $a$ and $a+s$, where $s>0$ and $a+s+t\le r$. Put $j=r-a-s-t$. Form the remainder $U$ of

~~~math
           T^j(1-T^s)(2^{h_r} W(T)-1)
                        \pmod{T^r-2}.
~~~

The coefficients from $T^j(1-T^s)W$ at positions $r-t,\ldots,r-1$ cancel. The degree before reduction is below $2r-t$ so no wrapped coefficient reaches those positions. The exceptional polynomial $T^j(T^s-1)$ has degree at most $r-t$ and never wraps. Thus $U(x)=0$, $\deg U\le r-t$ and the sum of absolute coefficients is at most $2+4\cdot 2^{h_r}rk$.

To see $U(\alpha)\ne0$, use a place over two with valuation $v(2)=1$. For any fixed nontorsion unit $z$ in the number field,

~~~math
                  v(z^s-1)\le C_z+\log_2 s.                           \tag{6}
~~~

Indeed $s$ must be a multiple of the residue order for positive valuation. Starting with that power, odd powers preserve the valuation of the difference from one, by the geometric sum. Squaring increases the positive valuation $b$ to at least $\min(2b,b+1)$ and increases it by exactly one once $b>1$. The initial finite steps have finite valuations since $z$ is nontorsion. This proves (6).

Since $j+s\le r-t$, the exceptional term evaluated at $\alpha$ has valuation less than $h_r$ for large $r$, by (6). The other terms have valuation at least $h_r$. Consequently

~~~math
       \ln q\le\ln|\mathop{\mathrm{Norm}} U(\alpha)|
            \le (r-t)H+d\ln(2+4\cdot 2^{h_r}rk).
~~~

The extra logarithmic cost is $O_P(\ln r)$, proving (5). With $r=2t$ the same proof gives the two bounds of (4) for this test.

**It even suffices to find two linearly dependent blocks over the rationals.** Here we claim the test of positivity. Use coprime integers $c,e$, not both zero, such that $c$ times the later block equals $e$ times the earlier block. We can take $|c|,|e|\le k$ by one nonzero coordinate, or take one coefficient zero if a block vanishes. Use $c-eT^s$ in place of $1-T^s$. To have $U(\alpha)=0$ would require $c-ez^s$ to have valuation at least $h_r$ for every conjugate $z$ at a single chosen place over two in the splitting field. This forces $c,e$ odd. Choose two conjugates $z_1,z_2$ of different absolute values, which exist since $H>0$ and $\alpha$ is a unit. Subtraction would give

~~~math
                v((z_1/z_2)^s-1)\ge h_r ,
~~~

contrary to (6). The coefficient sum bound becomes $2k+4\cdot2^{h_r}rk^2$. This retains at least half the lower rate, which suffices. In particular the locations, offset, rational proportionality and digits of the blocks can all be chosen after the input is known.

The two blocks may even come from **different representations** of the same target, provided their start positions differ. If the later one is in $V$ and the earlier one in $W$, replace the numerator before reduction by

~~~math
       T^j\left(c(2^{h_r}V-1)-eT^s(2^{h_r}W-1)\right).
~~~

Every bound is unchanged. In particular, on the lower-bound inputs the start position is determined by the vector of $t$ digits up to rational scaling, across the entire set of representations with subexponential digits.

## An Abel limit and the converse

Use the original single-residue test and the integer coefficients

~~~math
       a_t=\max\{0,\lceil\log_2(K_L(t)/9)\rceil\},
       \qquad A_L(z)=\sum_{t\ge1}a_t z^t .
~~~

Each coefficient counts extra doublings of the digit bound beyond nine. By (1) and (2),

~~~math
   \lim_{t\to\infty}\frac{a_t}t
     =\lim_{\rho\uparrow1}(1-\rho)^2 A_L(\rho)
     =\frac{\sigma_L}{\ln2}.                                          \tag{7}
~~~

The second limit follows by summing the linear term and bounding an $o(t)$ remainder by $\epsilon t$ past a fixed index. Both equalities also hold if $K_L$ is replaced by $R_L$ from (5).

Here one direction of the converse has a finite certificate. For the original series a single $a_s>0$ implies $K_L(s)\ge10$. Thus for **every** $s$ with $a_s>0$,

~~~math
     \lim_{\rho\uparrow1}(1-\rho)^2 A_L(\rho)
             \ge\frac{\ln(10/(3\pi))-2u}{s\ln2}>0.
~~~

In particular a vanishing lower limit forces the entire series to vanish. This step uses the finite estimate and the matching construction. For general nonnegative coefficients a zero normalized Abel limit would still allow isolated large terms.

If $\sigma_L>0$ it is attained. Indeed one positive candidate bounds the degrees of all better candidates by $u$ divided by that candidate. The coefficient bounds from expanding a monic polynomial of bounded degree and bounded measure leave a finite list. For a maximizing polynomial $P$ of degree $d$, the limit in (7) is irrational. Otherwise $M(P)^b=2^a$ for some positive integers $a,b$, whereas $M(P)$ is an algebraic unit. This follows by taking the product of all exterior roots up to sign, pairing complex conjugates.

Consequently **either $A_L$ vanishes identically or the unit circle is its natural boundary**. In the latter case the radius is one by positive linear growth. The [Pólya–Carlson theorem](https://arxiv.org/abs/2312.00428) leaves only rational functions as the alternative to a natural boundary. A rational series with integer coefficients is rational over $\mathbb Q$, since the linear equations giving a recurrence over $\mathbb C$ have rational entries and admit the same normalized solution over $\mathbb Q$ by row reduction. A rational function over $\mathbb Q$ with a finite normalized limit in (7) gives a rational value, a contradiction.

For the original series, proving rationality of the one real limit, or analytic continuation through any one boundary point, for a single $L$ would suffice. Neither property is established here.
