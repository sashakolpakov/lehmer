# One last increment through the entropy threshold

## The cost at the original bit length

Let $p$ be an odd prime with $n$ bits, $P=\ln p$, and let $x$ have multiplicative order at least $n$ modulo $p$. Use independent fair bits and put

~~~math
  H_j=\mathsf H\left(\sum_{i\lt j} B_i x^i\bmod p\right),\quad
  \sigma=H_n/n,\quad a=H_n-H_{n-1},\quad X=H_n-na,\quad L=\ln(1/a).
~~~

All lists start at position zero. The increments decrease weakly since each equals the information about the initial bit and adding independent noise decreases that information. They are positive since invariance under translation by one would require a uniform law on an odd prime cycle. In particular $`0<a\le\sigma`$, $X\ge\ln2-a$ and $`H_j\le ja+X`$ at **all** lengths.

Write $d(u)$ for the least degree of a nontorsion algebraic unit of log Mahler measure at most $u$, taking infinity when there is none. Use natural logarithms. For sufficiently small $\sigma$, with absolute positive constants $c,C$,

~~~math
     \boxed{H_n\ge na+
        c\,d\big(a(1+C e^{-c/a})\big)\,a^{-1/3}L.}                     \tag{1}
~~~

The same lower bound holds for the log number of distinct sums. Compared with the [degree estimate (16)](a-common-divisor-at-nearly-the-full-joint-depth.md#a-smaller-charge-for-the-coefficients), the term multiplying the degree uses the last increment even when it is much smaller than the mean. For example if $a\le u$ and $\sigma\le2a$, reaching this slope requires

~~~math
         n\gg d\big(u(1+C e^{-c/u})\big)\,u^{-4/3}\ln(1/u)
~~~

for small $u$. The estimate does not give a uniform positive lower bound for $a$.

There is a simultaneous lifting statement. Put

~~~math
   Y=X+P e^{-c/a},\qquad
   w=\left\lfloor\frac{P-CY}{a}\right\rfloor,\qquad
   U=L+\frac{Y}{\min(na,X/L)} .
~~~

For suitable absolute $c,C$, $w\ge2n$. There is a single nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$, satisfying

~~~math
   \ln M(\alpha)\le a(1+C e^{-c/a}),\qquad
   \deg\alpha\ll X a^{1/3}/L .                                         \tag{2}
~~~

Every polynomial of degree below $w$ with integral coefficient vector of Euclidean norm below $e^U$ vanishes at $x$ modulo $p$ exactly when it vanishes at $\alpha$. On **every subset** of the first $w$ sites the fair binary entropy at $\alpha$ exceeds that at $x$ by at most $C\min(na,X/L)\exp(-c e^{2U})$. In particular, when $\sigma\to0$ this comparison reaches $(1-o(1))P/a$ sites.

## Two lengths to control the dimension

Write $`C_b(j)`$ for the minimum of $`\ln\det M+b(j-\mathrm{rank}\,M)`$ over lattices of integer relations on the first $j$ sites, using Euclidean covolume. Write $`k_b(j)`$ for the codimension at greatest minimizing rank. Set $t=\ln\sqrt2$,

~~~math
                    v=\lceil X/a\rceil,\qquad z=\max(2n,v).
~~~

The [binary bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and the [codimension bound (7)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#integrating-the-deletion-estimate) give

~~~math
                C_t(v)\le48 H_v\ll X,\qquad k_t(v)\ll X/L
~~~

since $`H_v/v\le2a`$. In particular the optimizer has positive rank. By nesting, codimension cannot increase on raising the price or increasing the width from here. The [two-half bound (3)](the-rank-and-the-common-factor-from-one-entropy-increment.md#two-halves-pay-for-the-same-projection) also gives $`k_L(2n)\le5na`$. Thus at every $j\ge z$,

~~~math
              k_t(j)L\ll X,\qquad k_L(j)\ll\min(na,X/L).              \tag{3}
~~~

We record what happens at a pair of equal consecutive codimensions at price $b\ge L$, starting at a width $l\ge z$ with cost below $P$. The [consecutive-width and projection argument](the-rank-and-the-common-factor-from-one-entropy-increment.md#one-factor-and-one-rate) supplies the polynomial $F$ of degree $`D=k_b(l)`$ whose fitting multiples are the optimizer. For the exact degree, both end positions must be active. Otherwise shifting the optimizer one place towards the unused end gives another optimizer contained in it by maximality, contradicting the extreme active position. Thus the consecutive shifts span from the first to the last position. The polynomial vanishes at $x$, has nonzero endpoints, and its marked irreducible factors are nontorsion by nesting from width $n$ and the cycle bound there. We use this only when $`C_b(l)/l\ll a`$, so Jensen gives $h=\ln M(F)\ll a$, forcing the endpoints to be units. Take $F$ monic.

For the full remainder modulo $F$ the entropy lost in reduction on any mask through $l$ is $`O(D\exp(-c_1 e^{2b}))`$ by [the projected entropy estimate (4)](the-rank-and-the-common-factor-from-one-entropy-increment.md#two-halves-pay-for-the-same-projection). Also

~~~math
                         h\le a(1+C_1 e^{-c_2/a}).                    \tag{4}
~~~

Indeed the entropy increase in the full remainder from $n$ to $2n$ is at most $`na+O(D\exp(-c_1/a^2))`$, using $b\ge L$. Each of those increments is at least $`h(1-O(e^{-c_3/h}))`$ by the [full polynomial estimate](the-rank-and-the-common-factor-from-one-entropy-increment.md#what-a-second-factor-at-the-same-residue-must-cost). Now use (3). These facts include repeated factors.

## Extending the price bound

First we show $`C_L(z)\le za+O(Y)`$, taking $c$ small enough throughout. If $`a<\sigma/2`$ then $`na<X`$, $za\ll X$ and $`C_t(z)\le48 H_z\ll X`$. Use (3) to raise the price. Otherwise $z=2n$. By [the prefix estimate (7)](positive-fourier-vectors-at-the-last-entropy-increment.md#keeping-the-excess-on-a-short-prefix) there is a monic unit polynomial $G$ vanishing at $x$ modulo $p$ with

~~~math
        n|\ln M(G)-\sigma|+E_G(n)+d_G L\ll Y ,
~~~

where $`d_G=\deg G`$ and $`E_G(j)`$ denotes log volume of the first $j$ coefficient shifts minus $j\ln M(G)$. Here $a\le\sigma\le2a$, so the exponential error there is absorbed in $Y$. Test the fitting multiples at width $2n$, using $`E_G(2n)\le2E_G(n)`$ by splitting the shifts. This proves the bound in both cases.

At price $L$, extending from $z$ by up to $`k_L(z)`$ positions costs at most $`L k_L(z)\ll X`$ by padding. All these costs are below $P$ since $za+Y\ll n\sigma$ for small $\sigma$. The positive codimensions are nonincreasing, so a consecutive equality occurs. Use its earlier width $l$ and polynomial $F$ as above. Since $X\le za$, we have $`C_L(l)\ll za`$. The optimizer cost at $l$ gives

~~~math
                  E_F(l-D)\le z(a-h)_+ + O(Y).
~~~

Here $l-D\ge z/2$, and $D\ll X/L$. At each $z\le j\le P/a$, monotonicity and the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) give

~~~math
                 E_F(j)\le C_4\big(z(a-h)_+ +Y\big).
~~~

Indeed $\ln((l-D)/D)\gg L$ by (3) and $\ln(j/z)\le L+O(1)$ since $z\ge2n$ and $P\asymp n$. At $j=w$ we have $`w\ge C_4 z`$ for sufficiently small $\sigma$, since $za/P=O(\sigma)$. Testing with $F$ gives

~~~math
           C_L(w)\le wh+C_4 z(a-h)_+ +O(Y)\le wa+O(Y).                \tag{5}
~~~

The last inequality uses (4) for $h>a$. This is why a deficit in the measure of the earlier polynomial does not enlarge the final error.

By (3), raising the price to $U$ at $w$ and checking the next $`k_U(w)`$ widths costs only $O(Y)$. Choose $C$ large enough in $w$ to keep all costs below $P$, then $\sigma$ sufficiently small. The constants in (5) hold whenever $`C_4 z\le w\le P/a`$ and are independent of this choice. Take another consecutive equality there. Its cost divided by width is $O(a)$ since $w\asymp P/a$. Choose $\alpha$ at a marked irreducible factor of the new polynomial. The projection bound and (4) prove the measure and entropy assertions, since this factor determines the residue and is determined by the full remainder. The projected relation lattice off the optimizing span has shortest nonzero length at least $e^U$ by the price comparison. This proves the asserted exact test by zero padding.

Finally the entropy of the first $v$ sites at $\alpha$ is at most $`H_v+O(X/L)\ll X`$ by the same projection estimate. Thus the negative log peak per site is $O(a)$ there. The [degree-uniform fourth-root bound (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) gives $\deg\alpha\ll v a^{4/3}/L\ll X a^{1/3}/L$. This proves (2), and (1) follows by the definition of $d(u)$.

## The degree term at every alphabet size

Put $`A=\sum_{i<n}\{0,x^i\}`$, $`S=\ln|A|`$, $s=S/n$ and $\delta=s^{1/20}$. Write $`h_d`$ for the least positive log Mahler measure of an algebraic unit of degree at most $d$. For $s$ sufficiently small and all integers $j\ge1$,

~~~math
 \boxed{\displaystyle
   \ln|j A|\ge\min\left\{P-C\delta S,
      \ \min_{2\le d\le n}
       \big(nh_d+d\ln j+c d a^{-1/3}L\big)\right\}.                    \tag{6}
~~~

When the first lower bound fails, the second holds with the degree and log measure of a nontorsion unit reducing to $x$. In particular at $j=1$ the second bound always holds for small $s$, since $S=ns$ and $P\asymp n$. This keeps the coefficient one on the log measure and uses the last entropy increment for the degree term.

We use the [alphabet bound (1)](a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#counts-at-one-multiplier) at price

~~~math
     \tau=\ln j+\tfrac12\ln(1/s)-C_0,\qquad
     \ln|jA|\ge C_\tau(n)-O(\delta S).
~~~

For $a\ge s/10$ the [proof of (2) there](a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#keeping-the-exact-slope-and-alphabet-coefficient) suffices since $a\le s$. The order condition $`\mathrm{ord}_p(x)\ge n`$ is enough here. The width of its consecutive equality is at most $n$, so all powers of a marked root of unity used in the cycle argument are distinct.

Assume now $`a<s/10`$. If $`\tau<L`$, use (2) above directly. The unit there has $d\ln j\le dL\ll X a^{1/3}=o(S)$, $`n\ln M(\alpha)\le2na<S/5`$ and $d a^{-1/3}L\ll X\le S$. Thus $`\ln|jA|\ge S`$ pays all three terms for sufficiently small $c$.

### Extending the price without losing the power saving

Suppose $\tau\ge L$. We may assume $`C_\tau(n)<P-C_1\delta S`$ for an arbitrarily large absolute $`C_1`$, since otherwise the first bound in (6) holds after enlarging $C$. For $y\ge n$ and $t\le b\le\tau$,

~~~math
         C_\tau(y)-C_\tau(n)\le C_b(y)-C_b(n).                       \tag{7}
~~~

Indeed the derivative in price equals the codimension almost everywhere, and that codimension cannot increase with width by nesting and shift inclusion, since the optimizer at width $n$ is already nonzero at price $t=\ln\sqrt2$. At any fixed price $b$ the cost is concave in width from zero. Test at adjacent widths with the intersection and sum of a minimizer and its one-place shift, using [submodularity of log covolume](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

Take $y=n+2\lceil\delta n\rceil$. By (7) with $b=t$, concavity and $`C_t(n)\le48S`$, the increase is $O(\delta S)$. Thus $`C_\tau(y)<P`$ for large enough $`C_1`$.

We also have $`k_L(n)\ll na`$ directly at the original width. Indeed

~~~math
   \tfrac L2 k_L(n)\le C_L(n)-C_{L/2}(n)
                     \le C_L(2n)-C_{L/2}(n)\ll naL.
~~~

For the last step, the [projected cube bound](../2026-12-22/entropy-and-support-on-longer-words-from-one-endpoint.md#counting-the-longer-words) bounds $`H_n-C_{L/2}(n)`$ at codimension $k>0$ by $k(\ln2+\tfrac12\ln(\mathrm e n/k)-L/2)$, whose maximum is $O(na)$. At $k=0$ use zero. Also $`C_L(2n)\le H_n+O(naL)`$ by starting at the fixed price of [the doubled estimate (5)](the-rank-and-the-common-factor-from-one-entropy-increment.md#the-support-bound-and-the-available-determinant-budget), then using codimension at most $5na$ to raise the price.

### Reading the degree from the excess

Choose consecutive equal codimensions starting between $n+\lceil\delta n\rceil$ and $y-1$. This is possible since the positive codimensions are nonincreasing and at most $`k_L(n)\ll na=o(\delta n)`$. Let $l$ be the earlier width, $F$ its polynomial and $D$ its degree. The optimizer at $t$ on the first $n$ sites lies in the fitting multiples of $F$, has rank $n-O(S)$ and log determinant $O(S)$. As in the [one-factor argument](the-rank-and-the-common-factor-from-one-entropy-increment.md#one-factor-and-one-rate), Jensen on its echelon basis gives $h=\ln M(F)\ll s$, so $F$ has unit endpoints, and the cycle test excludes marked cyclotomic factors.

In fact $h\le2a$. The increase in binary entropy modulo $F$ from $n$ to $l$ is at most $(l-n)a+O(D\exp(-c/a^2))$ by projection at price $\tau\ge L$. Since $D\ll S$ and $l-n\ge\delta n$, the error is $o((l-n)a)$. Apply the [increment bound](the-rank-and-the-common-factor-from-one-entropy-increment.md#what-a-second-factor-at-the-same-residue-must-cost) to the full polynomial, giving at least $(1-e^{-2h})/2$ per increment.

Set $`Z=C_\tau(n)-nh-D\ln j`$. Integration in price gives

~~~math
 C_\tau(n)\ge C_t(n)+D(\tau-t)\ge S/2+D\ln j,
 \qquad Z\ge 3S/10 ,
~~~

using the binary comparison and $`a<s/10`$. Thus $`\ln|jA|\ge nh+D\ln j+Z/2`$. At width $l$, the optimizer cost is $`(l-D)h+E_F(l-D)+D\tau`$, at most $`C_\tau(n)+O(\delta S)`$. Hence $`E_F(l-D)\ll Z`$.

Take $v'=\lceil Z/a\rceil\ge n$. The angular width comparison used in (5) gives $`E_F(v')\ll Z`$. Indeed $l-D\asymp n$, $\ln(v'/n)\le L+O(1)$ since $Z\le P$, and $\ln(n/D)\gg L$. For the last assertion use $`D\le k_L(n)\ll na`$.

Choose a marked irreducible factor of degree $d$ and a root $\alpha$. By the [recurrence volume estimate](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width), the log support at $\alpha$ in $v'$ places is $`O(v'h+E_F(v')+D)=O(Z)`$. The fourth-root bound gives $d\ll v'a^{4/3}/L\ll Z a^{1/3}/L$. Since $h\ge\ln M(\alpha)$ and $D\ge d$, this proves (6).

## One unit through the power-saving cutoff

In fact **one unit suffices in (6)**. For a sufficiently large absolute $`C_2`$ let $J$ be the largest integer $j$ with

~~~math
                     \ln|jA|\le P-C_2\delta S .
~~~

This includes $1$ for small $s$ and terminates since $1\in A$. There is one nontorsion unit $\alpha$ reducing to $x$, of degree $d\le n$ and log measure $H\le a(1+C e^{-c/a})$, such that

~~~math
          \ln|jA|\ge nH+d\ln j+c d a^{-1/3}L
                           \qquad(1\le j\le J).                         \tag{8}
~~~

Write $`\tau_j`$ for the price $\tau$ of (6) and $`T=\max(L,\tau_J)`$. We have $`C_L(n)\ll S`$. For $`a<s^2`$ this follows from $`C_L(2n)\le H_n+O(naL)`$. Otherwise $L\le2\ln(1/s)$, and $`C_L(n)\le C_t(n)+Lk_t(n)`$ suffices because the [codimension bound (7)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#integrating-the-deletion-estimate) gives $`k_t(n)\ll S/\ln(1/s)`$.

Put $q=\lceil\delta n\rceil$. By (7), the extension cost from $n$ to $n+4q$ at price $T$ is $O(\delta S)$. Thus $`C_T(n+4q)<P`$ by the bound just proved if $T=L$, and by the alphabet estimate at $J$ otherwise, choosing $`C_2`$ sufficiently large. Select a consecutive equality at price $T$ with earlier width between $n+3q$ and $n+4q-1$, as in the proof of (6). Call its polynomial $`F_{\star}`$ and its degree $D$. Choose $\alpha$ at a marked irreducible factor. In particular $`d\le D\le k_L(n)\ll na`$. As in that proof $`\ln M(F_{\star})\le2a`$. Applying instead the full increment bound used for (4) gives $H\le a(1+C e^{-c/a})$, since $D\exp(-c e^{2T})/q\ll a\exp(-c'/a)$ by $\delta\ge a^{1/20}$.

By nesting, $`F_{\star}`$ divides every polynomial generated at a consecutive equality of smaller or equal price and width at most $n+2q$. Indeed its multiples contain every row of that earlier optimizer after padding. Thus for $a\ge s/10$ the proof of (6) can take $\alpha$ throughout, since the [shorter-width argument](a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#keeping-the-exact-slope-and-alphabet-coefficient) works with any marked factor. The same holds for $`a<s/10`$ when $`\tau_j\ge L`$.

For $`a<s/10`$ and $`\tau_j<L`$ take a consecutive equality at price $L$ starting between $n+q$ and $n+2q-1$. Its cost is $O(S)$, so the polynomial $F$ there has $`E_F(n)\ll S`$ by concavity, degree $O(na)$ and log measure at most $2a$. As in the last step of (6), extend the excess bound to $\lceil S/a\rceil$ by angular comparison. Since $`F_{\star}`$ divides $F$, the same recurrence volume and fourth-root estimates give $d a^{-1/3}L\ll S$ for the chosen $\alpha$. Now $nH\le S/5$ and $d\ln j\le dL=o(S)$, proving (8) also in this range.

## A count in every residue

For the same $\alpha$ let $`M_j`$ be the largest number of distinct readings at $\alpha$ in one residue, on $n$ positions with digits through $j$. With $D$ as above and $`L_s=\ln(1/s)`$,

~~~math
 \begin{aligned}
   \ln M_j&\ll D\ln\left(1+\sqrt{S/D}\,j/J\right)
                            &&(1\le j\le J),
   \\ \sum_{j=1}^J\frac{\ln M_j}{j}
      &\ll D\ln^2(2+S/D)\ll S\frac{\ln^2 L_s}{L_s}.
 \end{aligned}                                                        \tag{9}
~~~

This uses the cutoff in (8). The [weighted projection estimate](the-loss-in-each-residue-before-saturation.md#one-lift-for-all-alphabets) gives a smaller total error with a larger required deficit from $P$.

Pad the words to the width of the optimizer for $`F_{\star}`$. Subtract one word in the given residue, project off the optimizing span and scale by $e^{-T}$. The images lie in a weakly stable lattice of rank $D$ by the projected sublattice test used in (4). Different readings at $\alpha$ give different images since the optimizing span consists of multiples of $`F_{\star}`$. The radius is at most $e^{-T}j\sqrt n\ll z\sqrt D$, with $`z=\sqrt{S/D}\,j/J`$, by $`T\ge\tau_J`$. Thus the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives

~~~math
       \ln M_j\le C D z^2/\lambda^2-D\ln(1-e^{-c/\lambda^2})
                      \qquad(\lambda>0).
~~~

Take $\lambda^2=z$ for $z\le1$ and $\lambda^2=z^2$ otherwise. This proves the first assertion. For the second, compare the sum to $`D\int_0^{\sqrt{S/D}}\ln(1+t)\,dt/t`$ using the decreasing integrand, then use $`D\le k_t(n)\ll S/L_s`$ and eventual decrease of $\ln^2(2+x)/x$.
