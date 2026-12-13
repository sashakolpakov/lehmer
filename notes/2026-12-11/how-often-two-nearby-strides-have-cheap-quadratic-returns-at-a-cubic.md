# How often two nearby strides have cheap quadratic returns at a cubic

At $n=\lfloor\log_2p\rfloor$ put $j=\lfloor\log_3n\rfloor$ and $N=2^j$. A positive stride $a$ is affordable at $x$ if $(2-x^{2a})^j$ is an integer combination of $1,x,\ldots,x^{n-1}$ of coefficient one-norm at most $N$. Count only strides fitting the ordinary expansion, so $2aj<n$.

Let $\theta=1.324717957\ldots$ be the real root of $T^3-T-1$, set $\tau=\arccos(\sqrt{\theta+1}/2)$ and write $`\|s\|_{2\pi}=\min_{m\in\mathbb Z}|s-2\pi m|`$. For any fixed positive integer gap $b$, at **every sufficiently large prime** with a root $x$ of the plastic polynomial, the number of pairs $a,a+b$ of affordable fitting strides is

```math
 \left(\frac{(\pi-2\tau-\|2b\tau\|_{2\pi})_+}{2\pi}
       \frac{\ln2}{\ln\theta}+o(1)\right)j .                         \tag{1}
```

For consecutive strides the coefficient is $0.12795698\ldots$. The number of individual affordable strides is asymptotic to $((\pi-2\tau)/(2\pi))(\ln2/\ln\theta)j$. These marks have only $\asymp p^{\log_2\theta}$ ordinary binary sums with $\log_2\theta=0.40568523\ldots$. Their root-primes have density $2/3$, still of density $2/3$ after requiring order greater than $n^2$. Thus even a positive proportion of successful adjacent pairs on intervals of length comparable to $j$ is compatible with this exponent. A second cubic below gives entire consecutive runs and exponent $0.55146\ldots$. Both examples have no conjugates on the unit circle. [Plastic root primes, order and support](the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md#the-density-of-primes-at-the-two-consecutive-exponents)

## The exact set of directions allowed by the contracting conjugate

Work first in the number field. Let $z$ be the upper-half-plane conjugate of $\theta$ and $r=|z|=\theta^{-1/2}$. Since $\mathop{\mathrm{Re}}z=-\theta/2$, write $z=-r e^{-i\tau}$. Here $\pi/6<\tau<\pi/4$ by $1<\theta<2$. Consider the closed cone generated in $\mathbb C$ by the directions $1\pm z^k$ for $k\ge0$. Its arc of directions is exactly

```math
              I=[-\tau,\pi-3\tau].
```

Indeed the two bounding vectors are $\ell=1-z^3=-z$ and $u=1+z=z^3$. For $k\ge4$, $\mathop{\mathrm{Im}}((1\pm z^k)\bar\ell)\ge\mathop{\mathrm{Im}}z-r^{k+1}>0$. The strict inequality follows from $r^{10}<(\mathop{\mathrm{Im}}z)^2$, equivalent by $\theta^3=\theta+1$ to $2\theta^2+2\theta>5$. For $k=1,2,3$ the modulus of the perturbation to $\mathop{\mathrm{Im}}z$ in this same expression is $r^2|\mathop{\mathrm{Im}}z^{k-1}|$, respectively zero, $r^2\mathop{\mathrm{Im}}z$ and $\mathop{\mathrm{Im}}z$. For the upper boundary, $\mathop{\mathrm{Im}}(u\overline{1\pm z^k})\ge\mathop{\mathrm{Im}}z-r^{k+3}>0$ for $k\ge2$. For $k=1$ one vector is $u$ itself and the other gives $2\mathop{\mathrm{Im}}z$. The cases $k=0$ lie on the nonnegative real ray or at zero. This proves the claim.

Let $A_a=N-(2-z^{2a})^j$. Every word of cost at most $N$ representing the target natively gives $A_a$ in this cone. Each unit of its cost supplies a vector $1\pm z^k$ and any of the $N$ unused units supplies the vector $1$. Conversely, at directions of $A_a$ in a fixed closed subarc of the interior of $I$, write

```math
             A_a=h_0+h_1u+h_2\ell,\qquad
       h_i\ge0,\quad h_0\gg |A_a|,\quad \sum h_i\ll |A_a| .          \tag{2}
```

Subtract a sufficiently small positive real multiple of $|A_a|$ while staying in the cone and resolve the remainder on its two bounding rays. The constants depend only on the chosen subarc.

## When the direction condition suffices

Put $H=\ln\theta$ and $B=(\ln2)/H$. On any range $\epsilon j\le a\le (B-\epsilon)j$ with $\epsilon>0$, the binomial theorem gives, uniformly,

```math
 A_a=\tfrac12 Nj z^{2a}(1+O(jr^{2a})),\qquad
             |A_a|=o(N),\qquad |A_a|\gg_\epsilon e^{\epsilon Hj}.
```

Here the error is complex and tends to zero. For directions in the interior as in (2), the real polynomial $N-h_0-h_1-h_2-h_1T+h_2T^3$ takes the required value at $z,\bar z$ and has cost $N-h_0$ for large $j$. At the real expanding conjugate its error is at most $|2-\theta^{2a}|^j+O(N)$. Correct it by adding the corresponding multiple of

```math
           \left(\frac{T}{\theta}\right)^{2aj}
             \frac{(T-z)(T-\bar z)}{(\theta-z)(\theta-\bar z)} .
```

This changes neither contracting value and costs $O(1)$ since $\theta^{-2aj}|2-\theta^{2a}|^j\le1$ in this range. The real polynomial now agrees with the integral target at all three roots. Their difference is a real multiple of the monic cubic. Round its cofactor coefficientwise and subtract the resulting integral multiple of the cubic from the target. The additional cost is $O(aj)=O(j^2)$ and the width is at most $2aj+3<n$. The reserved amount $h_0$ absorbs both corrections. This gives affordability for every direction separated from the boundary inside $I$ and excludes every direction separated outside it by the necessary cone condition.

There is an upper cutoff even without a width bound. For any affordable integral native word $U$ write $k=N-U(0)$. Then $k\ge1$, since $k=0$ would force the constant $N$, whereas $(2-\theta^{2a})^j=N$ would require $\theta^{2a}=0$ or $4$, impossible for this unit. The nonconstant cost is at most $k$, so $\mathop{\mathrm{Re}} A_a\ge (1-r)k$. If $j r^{2a}\le1$ then $|A_a|\le Njr^{2a}$ by the binomial bound. This proves $a\le Bj+O(\ln(2j))$, also when $jr^{2a}>1$.

The angles of $z^{2a}$ equidistribute on the circle. If $z/\bar z$ were torsion, a Galois automorphism sending $z$ to $\theta$ would take it to a ratio of unequal moduli. On $\epsilon j\le a\le(B-\epsilon)j$ the two relevant directions differ asymptotically by $-2b\tau$. Remove arbitrarily small boundary neighborhoods and apply equidistribution to this moving interval, by subtracting its two prefix counts. The intersection of an arc of length $\pi-2\tau<\pi$ and its translate by $2b\tau$ has length $`(\pi-2\tau-\|2b\tau\|_{2\pi})_+`$. The two ranges omitted near the ends have total length $O(\epsilon j+\ln(2j))$ by the upper cutoff. Sending $\epsilon$ to zero proves (1) and the individual count. In particular the limiting interval overlap for $b=1$ has length $\pi-4\tau>0$.

At a cubic root modulo $p$, every modular witness to an affordable fitting stride lifts natively. Its difference from the literal expansion has degree below $n$ and cost at most $3^j+N$. If nonzero at $\theta$, the absolute norm is at most $(3^j+N)^3\theta^{n-1}<p$ for large $p$ and cannot be divisible by $p$. Every native witness reduces. All strides contributing in the native asymptotic satisfy $2(a+b)j+3<n$ for large $n$, and the proof counts fitting modular pairs uniformly at every reducing prime.

## A consecutive run at a second cubic

Let $0<\beta<1$ be the real root of $T^3+T-1$, whose other roots $v,\bar v$ have common modulus $\beta^{-1/2}>1$. Put $B'=(\ln2)/(2\ln(1/\beta))$. For every fixed $0<c<C<B'$, **every** integer $a\in[cj,Cj]$ is affordable in $O(j^2)$ sites when $j$ is large. Indeed the positive real constant $t=(2-\beta^{2a})^j$ matches the contracting conjugate with reserved cost $N-t\sim Nj\beta^{2a}/2$, uniformly and exponentially large on this interval. At each expanding conjugate correct separately using its quadratic Lagrange cardinal polynomial shifted by $(T/v)^{2aj}$ or its conjugate. After division by $|v|^{2aj}$ the sizes of the corrections are $O(1)$, since $|1-2v^{-2a}|^j\le\exp(2j|v|^{-2a})$ and $t/|v|^{2aj}=o(1)$. The paired interpolant is real. Cofactor rounding costs $O(j^2)$ and fits in the original budget.

The inverse $\beta^{-1}$ is the unique real expanding root of $T^3-T^2-1$, between one and two. Its other conjugates contract. Real binary sums occupy an interval of length comparable to $\beta^{-n}$ with maximum gap one, because for any base in $(1,2)$ the two first-digit subintervals of $[0,1/(\beta^{-1}-1)]$ cover that interval. Iteration and comparison of lengths give $\gg\beta^{-n}$ distinct values. The conjugate box and the discrete power-basis lattice give the matching upper bound. Reversing the word preserves cardinality at $\beta$. The cubic has discriminant $-31$ and Galois group $S_3$, so its root-primes have density $2/3$. At every sufficiently large root-prime ordinary binary sums have the same partition as the native sums, by the norm bound $n^3\beta^{1-n}<p$. Consequently these long consecutive runs occur at original support exponent $\log_2(1/\beta)=0.55146\ldots$. As at the plastic cubic, removing orders at most $n^2$ preserves the prime density.

## When the two witnesses are translates of one another

There is a positive original-growth conclusion when one more equality is visible in the two modular readings. Fix $B>0$. Allow integers $1\le a,b,j\le n^B$ and $bj\le t\le n^{2B}$ and let $U,V$ represent the respective targets at strides $a,a+b$. Suppose

```math
                V(x)=x^tU(x),\qquad
       \mathop{\mathrm{ord}}_p(x)\nmid2b,\quad
       \mathop{\mathrm{ord}}_p(x)\nmid2(2a+b).                            \tag{2}
```

In particular (2) can be tested when one witness is obtained by shifting the other by $t$ sites. No bound on their coefficient cost is needed for this conclusion. On a density-one set of primes the reciprocal collision probability $K_2(x)$ for two independent fair binary words of ordinary width satisfies $K_2(x)\ge p^{0.4}$ at every sufficiently large prime and all such parameters. When $t=bj$ and $\gcd(j,p-1)\le2$, one has the stronger $K_2(x)\gg_B p/n^{O_B(1)}$.

Put $h(v)=2/v-v$ and $u=t/j-b\ge0$. Equation (2) gives $h(x^{a+b})^j=x^{t-bj}h(x^a)^j$. A nonzero complex root of its cleared polynomial therefore satisfies $|h(y^{a+b})|=|y|^u|h(y^a)|$. At a unit-circle root, $|h(t)|^2=5-4\cos(2\arg t)$, so either $y^{2b}=1$ or $y^{2(2a+b)}=1$. Thus the modular order conditions exclude reductions of all cyclotomic factors. At any nontorsion reciprocal unit factor, apply the same equality at a conjugate $y$ off the unit circle and its inverse. Subtracting the two squared moduli uses

```math
                |h(t^{-1})|^2-|h(t)|^2=3(|t|^2-|t|^{-2}).
```

Take $r=|y|>1$ and write $D(m)=3(r^{2m}-r^{-2m})$. Subtraction gives $D(a+b)=r^{-2u}D(a)+(r^{-2u}-r^{2u})|h(y^a)|^2\le D(a)$, contradicting strict increase. Every remaining unit factor has measure at least $\theta$ by Smyth. The finite two-group Gaussian inequality then gives its native reciprocal collision probability at least $2^{c n}$ with $c=\tfrac12\log_2(\Theta(1/2)/\Theta(\theta^4/2))>0.4$, where $\Theta(s)=\sum_{m\in\mathbb Z}e^{-sm^2}$. Nonunits have fully injective native binary readings. The cleared host $(2-T^{2(a+b)})^j-T^t(2-T^{2a})^j$ has degree $O(n^{2B})$ and log measure $O(n^B)$. Its content divides $2^j$ by its constant term, so an odd prime marking the host marks a primitive factor. For each host and each random binary difference word $W$, charge primes dividing a factor's nonzero resultant with $W$. Its log modulus is at most $(\deg P)\ln n+n\ln M(P)$ at factor $P$. Summing over factors, over the polynomial number of hosts and then averaging over $W$ charges only $n^{O_B(1)}$ dyadic primes in expectation. Markov deletes $o(2^n/n)$ primes per dyad with total excess collision probability above $2^{-n}n^{O_B(1)}$, by choosing the exponent sufficiently large. Adding this error preserves the stated $0.4$ exponent simultaneously. [Finite two-group Gaussian estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Explicit numerical bound and resultant transfer](binary-growth-when-two-powers-average-to-the-middle-site.md#transferring-the-bounds-to-every-qualifying-mark-on-a-good-prime)

Finally suppose $t=bj$. The values $h(x^a)$ and $h(x^{a+b})$ cannot both vanish under the first order condition. If $\gcd(j,p-1)\le2$, their ratio is $`\sigma\in\{1,-1\}`$. In the field, $2-x^{2(a+b)}=\sigma x^b(2-x^{2a})$ factors as $(1-\sigma x^b)(2+\sigma x^{2a+b})=0$. Hence $x^{2a+b}=-2\sigma$. Even without deleting primes, the ordinary window contains $\lceil n/(2a+b)\rceil$ sites in this progression. Their signed-base-two binary sums give at least $\min(p,2^{\lceil n/(2a+b)\rceil})$ distinct residues, since changing signs complements the corresponding bits up to translation. For the near-full density-one bound, the one-site host $T^{2a+b}+2\sigma$ has only nonunit factors, since no unit can have a power equal to $\pm2$. The same polynomial resultant charge now adds its error to the native probability $2^{-n}$. [Prime estimates for a power equal to two](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-at-roots-of-doubling-in-prime-cycles.md)

## A pair whose first witness can be centered

Return to $j=\lfloor\log_3 n\rfloor$. Fix $B>0$ and suppose $a,b\ge1$, $a+b\le n^B$, and $`\mathop{\mathrm{ord}}_p(x)>n^2`$. Suppose the two values

```math
                    h(x^a)^j,\qquad (2-x^{2(a+b)})^j
```

each have a representation of cost at most $2^j$ in the original $n$ sites. The first condition follows in particular if an ordinary witness for stride $a$ uses only sites of index at least $aj$, by translating its sites to the left by $aj$. On a density-one set of primes these tests imply

```math
        \frac{\ln|S_n(x)|}{n}\gg
              \left(\frac{\ln\ln(4+b)}{\ln(4+b)}\right)^3 .            \tag{3}
```

This gives a positive exponent for each fixed gap independently of the starting stride.

Write $s=n^{-1}\ln|S_n(x)|$. For sufficiently small $s$ the ordinary inverse gives a marked reciprocal nontorsion unit $y$ of degree $d$ and logarithmic measure $H\ll s$. Both witnesses lift to this label outside a common density-zero prime set. The proof for ordinary witnesses counts $\exp(o(n))$ polynomials of cost at most $2^j$ and $\exp(O(n/\ln n))$ labels, and omits prime divisors of nonzero witness norms. For the centered test use the integral comparison $(2-T^{2a})^j-T^{aj}U(T)$, still of polynomial degree and with the same bound on coefficient cost. The same dyadic count therefore applies simultaneously. [Ordinary inverse, witness count and degree bound](forcing-a-quadratic-return-by-choosing-the-stride.md#every-lifted-witness-places-the-conjugates-in-one-half-plane)

At any inside conjugate $z$ of $y$, put $r=|z|^a\le1$. The centered bound gives $|h(z^a)|\le2$, so

```math
        \cos(2a\arg z)\ge(4r^{-2}+r^2-4)/4\ge1/4.
```

The last expression is minimized at $r=1$ on $(0,1]$. The ordinary second bound gives $\cos(2(a+b)\arg z)>0$. Reciprocity passes both real-part angle conditions to all outside conjugates. The principal argument of every conjugate of $y^{2b}$ consequently has magnitude at most $\arccos(1/4)+\pi/2<\pi$. All conjugates avoid one fixed open sector about the negative real ray.

There is an absolute $\kappa>0$ such that every nontorsion unit subject to this sector exclusion has absolute logarithmic height at least $\kappa$. Otherwise a sequence with heights tending to zero would have unbounded degrees by Northcott and Kronecker, and a distinct subsequence would equidistribute on the whole circle by Bilu. The excluded sector contains a positive-length open arc, giving the contradiction. Applying this to $y^{2b}$ yields $2bH/d\ge\kappa$, also when the power field is smaller. Hence $d\ll bH\ll b$. Dobrowolski's degree bound for $H$ gives (3), with bounded degrees covered by Northcott and Kronecker. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf) · [Dobrowolski's measure bound](https://doi.org/10.4064/aa-34-4-391-401)

The same conclusion, with constants depending on a fixed $0<\eta<1$, holds for two ordinary witnesses if one has cost at most $(2-\eta)^j$ and the other has cost at most $2^j$. At the improved stride the squared modulus bound gives $\cos(2a\arg z)\ge (4+r'^2-(2-\eta)^2)/(4r')\ge\sqrt{4-(2-\eta)^2}/2$, with $r'=|z|^{2a}>0$, by arithmetic-geometric mean. This again leaves an open sector excluded for the stride difference, independently of $a$.

## Which translations give nearly full growth without a coprimality test

There is a second source of growth in the alignment $V(x)=x^tU(x)$. Allow $0\le t\le n^{2B}$ and keep the two order exclusions of (2). Set $\Delta=|2b-t/j|$. At every sufficiently large prime of one density-one set, uniformly in the parameters, the following hold.

* If $0<\Delta\le1$, then $K_2(x)\gg_B p/n^{O_B(1)}$. This includes the central translation $t=bj$ for adjacent strides $b=1$, for every exponent $j$.
* For $\Delta>0$ put $k=\lceil\Delta\rceil$ and $m=\lceil n/k\rceil$. Then $K_2(x)\ge(2^{-m}+p^{-1}n^{O_B(1)})^{-1}$. When $t\ge bj$ the earlier $p^{0.4}$ bound also holds.
* At $t=2bj$ and odd $j$, the near-full bound holds. At $t=2bj$ and even $j$, it still holds unless $x^{2(a+b)}=1+x^{2b}$ in the field.

Indeed let $\alpha$ be a nontorsion algebraic unit at the cleared host, take an algebraic unit $s$ with $s^j=\alpha$, and use the original equality to obtain
```math
           2-\alpha^{2(a+b)}=\eta s^t(2-\alpha^{2a}),\qquad \eta^j=1.
```
The denominator used to form the ratio is nonzero, since no algebraic unit has a power equal to two. Reducing the equality modulo $2$ in the ring of integers of a number field containing $s,\eta$ gives $\beta=\eta^{-1}s^{2bj-t}\equiv1\bmod2$, using the unit property to divide. Whenever $\beta^2\ne1$, the nonzero algebraic integer $(\beta^2-1)/4$ has absolute norm at least one. Over a field of degree $D$ the upper bound $|N(\beta^2-1)|\le2^D\exp(2D h(\beta))$ therefore yields
```math
                    h(\beta)\ge\tfrac12\ln2 .
```
For $\Delta>0$ this applies and $h(\beta)=\Delta h(\alpha)$. Thus $h(\alpha^k)\ge(\ln2)/2$. Any algebraic unit annihilated by a nonzero signed word has every conjugate strictly in $1/2<|z|<2$, by the extreme digits after trimming. For such a unit the absolute height is half the average of $|\ln|z||$ and is strictly less than $(\ln2)/2$. Native fair binary words at $\alpha^k$ are consequently injective at every width. At $\alpha$ the $m$ sites $0,k,2k,\ldots<n$ already have this property, and independent convolution with the other sites cannot increase the collision probability above $2^{-m}$. The same resultant charges as before transfer this bound. At $t=0$ the leading coefficient of the host is a unit, so its content also creates no exceptional prime. A nonunit is injective on all original sites.

If $\Delta=0$, the congruence reads $\eta^{-1}\equiv1\bmod2$. The norm argument would give positive height to the root of unity $\eta^{-1}$ unless $\eta=\pm1$. The positive sign implies $\alpha^{2b}=1$, impossible here. The negative sign requires even $j$ and gives $\alpha^{2(a+b)}=1+\alpha^{2b}$ after cancellation. Every such native unit factor therefore divides that trinomial, and its modular roots satisfy the stated field equality. For example, without a cost condition the exact translation can indeed have a slow nontorsion unit factor for even $j$: take $\alpha^2=\theta$, $a=2$, $b=1$, so $\alpha^6=1+\alpha^2$. The scaled conjugate box gives $O(\theta^n)$ original endpoints since the full substitution polynomial has measure $\theta$ and no conjugate on the unit circle.
