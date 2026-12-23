# Multiplicative returns and additive expansion of progression steps

## An almost invariant family with an exact first order loss

Let $p$ be a prime of $d^3$ bits and $x$ a multiplier of order at least $d^3$. Write $m=d^2$ and

~~~math
      A=\sum_{i=0}^{m-1}\{0,x^i\},\qquad D=A-A,\qquad
                         s=\frac{\ln|A|}{m}.
~~~

Assume $s\le 1/100$ and two different words with digits $0,\ldots,2^d-1$ on the first $d+1$ powers have the same reading. Use the [unit from these tests](all-integer-patterns-on-one-step-at-the-full-logarithmic-height.md#a-single-progression-in-the-binary-differences), of degree $r\le d$, log measure $H$ and conjugate moduli $`\rho_1,\ldots,\rho_r`$, counting both members of a complex pair. We have

~~~math
        (\ln\ln d/\ln d)^3\ll H\le s\le H+O(r\ln d/m).
~~~

Write $a\cdot W$ for scalar multiplication in the prime field and $aW$ for the sum of $a$ copies.

**Theorem.** Fix $`0<\eta<1`$. For every positive integer $R$ with $r\ln R\le(1-\eta)mH$, put

~~~math
                          b=mH-r\ln R .
~~~

For all sufficiently large $d$ there is a symmetric set $W$ containing zero such that

~~~math
 \boxed{\begin{aligned}
       \ln|W|&=b+O(r\ln d),
       \\ \sum_{w\in W}\sum_{i=0}^{r-1} a_{w,i} x^i w&\in D
         \qquad\left(a_{w,i}\in\mathbb Z,\quad\sum_{w,i}|a_{w,i}|\le R\right).
 \end{aligned}}                                                       \tag{1}
~~~

In particular every nonzero member gives a progression of multiples through $R$. When $H\le 10^{-6}$ the entire family in (1) can be required to lie in a single translate of $A$.

The extra property is that **the same $W$ has the following two profiles**, with errors exponentially small in $b/r$. For any integers $`0=t_0\le\cdots\le t_k\le m`$ with $k+1\le2^{\lfloor d^2/2\rfloor}$,

~~~math
 \boxed{\begin{aligned}
    \frac{|\bigcap_{j=0}^k x^{t_j}\cdot W|}{|W|}
       &= e^{-t_k H}\left(1+O(e^{-b/(3r)})\right)
                       && (t_kH\le b/2),
    \\ \frac{|\sum_{j=0}^k x^{t_j}\cdot W|}{|W|}
       &=\left(1+O(e^{-b/(3r)})\right)
                     \prod_{i=1}^r\left(\sum_{j=0}^k\rho_i^{t_j}\right)
                       && ((t_j-t_{j-1})H\le b/2,\ 1\le j\le k).
 \end{aligned}}                                                       \tag{2}
~~~

In the sum the condition is on **adjacent** gaps, regardless of the total displacement. The intersection is actually unchanged on inserting all omitted times between the endpoints, even outside its displayed range.

For example, uniformly for $tH\le b/2$,

~~~math
 \begin{aligned}
        \ln\frac{|W+x^t\cdot W|}{|2W|}
              &=\sum_{i=1}^r\ln\cosh\left(\frac{t\ln\rho_i}{2}\right)
                      +O(e^{-b/(3r)}),
        \\ \ln\frac{|2W|}{|W|}&=r\ln 2+O(e^{-b/(3r)}).
 \end{aligned}                                                        \tag{3}
~~~

Here $t$ is nonnegative, with $t\le m$ automatic. Use $`\prod_i\rho_i=1`$. At $t=1$ the right side of the first line lies between

~~~math
               \frac{H^2}{3r}\quad\text{and}\quad\frac{H^2}{4}
~~~

for large $d$. In fact $`\sum_i|\ln\rho_i|=2H`$, $`\max_i|\ln\rho_i|\le H`$, and $\ln\cosh u$ is between $0.49u^2$ and $u^2/2$ on $[-1/100,1/100]$. The lower bound uses Cauchy–Schwarz. For the upper bound the rounding error is absorbed since $u^2/2-\ln\cosh u\ge u^4/48$ on the same interval, by integrating its second derivative $\tanh^2u\ge u^2/4$, and at least one $`|\ln\rho_i|\ge 2H/r`$. The proportion of steps lost under one multiplication is $1-e^{-H}+O(e^{-b/(3r)})$. The statements are for the constructed family of steps. No optimality over arbitrary subfamilies is assumed.

## Interpolating a product of intervals and disks

Let $P$ be the minimal polynomial of the lifted unit $\alpha$, let $O=\mathbb Z[\alpha]$, and embed it diagonally in the product of the real and complex places, using one complex place per conjugate pair. For a product $K$ of centered intervals and disks use $`a_i`$ for the radii, repeating the complex radii twice, and put

~~~math
                 \mu(K)=\sum_i\ln a_i .
~~~

Its volume is $`\exp(\mu(K))\,2^{r_1}\pi^{r_2}`$, for $`r_1`$ real places and $`r_2`$ complex ones. Write $\Delta$ for the covolume of $O$. The power basis gives

~~~math
       2^{-r_2}\le\Delta\le r^{r/2}\exp((r-1)H)
~~~

by the nonzero integer discriminant and Hadamard.

Use the [short multiplier and integer filling](all-integer-patterns-on-one-step-at-the-full-logarithmic-height.md#applying-the-covering-bound-to-the-common-grid). We recall the properties needed here. There is a monic integral multiple $Q$ of $P$, of degree $`k_0\ll r\ln(2r)`$, and an integral $G$ of degree less than $`k_0`$ divisible by $Q/P$ with $G(\alpha)\ne0$ and $`\ln\|G\|_1\ll\ln(2r)`$. Any integral remainder modulo $Q$ with a real coefficient representation in the first $m$ places and supremum norm at most $1/100$ has a signed binary representation there. For $H\le10^{-6}$ use instead the [version with a common center](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits), with the same bounds, so that one translate of all those remainders has binary representations.

We also need an integral polynomial $F$ of degree less than $2r$ such that

~~~math
             P\mid F,\qquad P^2\nmid F,\qquad \ln\|F\|_1\ll\ln(2r).
~~~

The first $r$ shifts of $P$ span a rank-$`r`$ integer lattice of log covolume $O(r\ln(2r))$ by the [shift determinant bound](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices), evaluated at length $2r$. Minkowski in its span gives a nonzero vector of length $\exp(O(\ln(2r)))$, which suffices by Cauchy–Schwarz. Its quotient by $P$ has degree below $r$.

Write $`\alpha_i`$ for the conjugates. Put

~~~math
       n=m-k_0-r,\qquad
       a_i=\frac{|F'(\alpha_i)|\max(1,\rho_i^{n-2r})}
                         {200 r^2 R\|F\|_1\|G\|_1}.
                                                                         \tag{4}
~~~

All radii are positive, and $n\ge2r$ eventually. With this choice the product $K$ satisfies

~~~math
                           \mu(K)=b+O(r\ln d).
                                                                         \tag{5}
~~~

Indeed the product of the absolute derivatives is at least one by the integral norm. The upper bound follows from $`|F'(\alpha_i)|\le2r\|F\|_1\max(1,\rho_i^{2r})`$ and the bounds on $`k_0`$ and the coefficient lengths.

For every $u\in K\cap O$ there is a polynomial of degree less than $n$, with real coefficients of magnitude at most $`1/(100R\|G\|_1)`$, representing $u$ modulo $P$. For each $i$ take $`e_i=n-2r`$ if $`\rho_i>1`$, and zero otherwise. With $`u_i`$ the embedding coordinates, use

~~~math
          \sum_{i=1}^r
              \frac{u_i X^{e_i}}{\alpha_i^{e_i} F'(\alpha_i)}
                    \frac{F(X)}{X-\alpha_i}.
~~~

Conjugate symmetry gives real coefficients and evaluation gives $`u_i`$ at every root. Each coefficient of $`F(X)/(X-\alpha_i)`$ has magnitude at most $`\|F\|_1`$ by synthetic division, using the recursion from the leading end when $`\rho_i\le1`$ and the constant end otherwise. Thus (4) suffices.

## The family of steps and the range of reduction

Take

~~~math
          W=\{G(\alpha)u\bmod(p,\alpha-x):u\in K\cap O\}.
~~~

For a combination in (1) choose the real representatives just constructed and multiply by $X^iG(X)$. The sum with the indicated coefficients has degree less than $m$ and coefficient sup norm at most $1/100$. Its remainder modulo $Q$ is integral. Indeed replacing any representative by an integral representative changes it by a real multiple of $P$, hence changes the product by a real multiple of $Q$. Integer filling gives the signed binary representation, or the common translation into the binary readings under the stronger hypothesis. Since zero occurs, subtracting the center in the latter case still gives a signed binary representation. This proves the inclusion in (1), also in characteristic zero.

For all comparisons in (2), equality after reduction is equivalent to equality in $O$. The difference of any two sums of up to $k+1$ shifted steps has a representative of degree less than $2m$ and coefficient one-norm at most $2m(k+1)$ by these signed binary representations. If the difference is nonzero its absolute norm has logarithm at most

~~~math
    2mH+r\ln(2m(k+1))\le(1/2+o(1))d^3\ln 2<\ln p.
~~~

Reduction to zero would make this norm divisible by $p$, a contradiction. This includes the injectivity needed for $W$ and for all pairwise comparisons of single steps. We may now cancel $G(\alpha)$ in characteristic zero. As $\alpha$ is a unit in $O$, the sets to count are exactly the intersections and sums of

~~~math
                 K_j\cap O,\qquad K_j=\alpha^{t_j}K .
~~~

The radii of $`K_j`$ are $`a_i\rho_i^{t_j}`$.

## Rounding products of intervals and disks

For any such product $C$ with positive radii $`c_i`$, the order $O$ has a measurable fundamental cell contained in $\delta C$, where

~~~math
                 \delta=10 r^{3/2}\exp(-\mu(C)/r).
                                                                         \tag{6}
~~~

Indeed divide each $`c_i`$ by $`\max(1,\rho_i^r)`$ and then multiply by $10\sqrt r\exp(-\mu(C)/r)$. The resulting volume is

~~~math
       2^{r_1}\pi^{r_2}(10\sqrt r)^r e^{-rH}>2^r\Delta
~~~

since $H\le0.01$. Minkowski gives a nonzero $u\in O$ in the new product. The $r$ independent vectors $u,\alpha u,\ldots,\alpha^{r-1}u$ each belong to $(\delta/r)C$. Rounding real coordinates in their basis gives a covering by translates of $\delta C$ by points of $O$. To obtain the cell, translate the points of any fixed fundamental cell into $\delta C$, choosing the first admissible translation in an enumeration of $O$.

When $r\delta=o(1)$, comparison with $(1\pm\delta)C$ yields

~~~math
             |C\cap O|=\frac{\mathop{\mathrm{vol}}(C)}{\Delta}
                                 (1+O(r\delta)).                         \tag{7}
~~~

For all sizes we also have

~~~math
      |C\cap O|\le (1+2e^{\mu(C)/r})^r,\qquad
              C\cap O=\{0\}\quad\text{if }\mu(C)<0.                    \tag{8}
~~~

For the first assertion rescale the coordinates by $`e^{\mu(C)/r}/c_i`$. This preserves the product of absolute values, counting complex coordinates twice. Distinct rescaled lattice points have sup distance at least one by the integral norm. Pack the open products of radius $1/2$ around them. The second assertion follows from the same norm bound directly.

In our range,

~~~math
       \frac br\ge\eta d H\gg_\eta d(\ln\ln d/\ln d)^3,
~~~

so (5) and (7) give the logarithmic size in (1). The radii of the intersection in (2) are $`a_i\min(1,\rho_i^{t_k})`$ as each sequence of radii is monotone. This gives invariance under inserting times. Its log product is $`\mu(K)-t_k H`$. If $`t_kH\le b/2`$, the error $r\delta$ for this intersection is at most

~~~math
                  \exp(-b/(2r)+O(\ln d))\le e^{-b/(3r)} .
~~~

Taking the ratio in (7) proves the intersection formula.

## Rounding the successive partial sums

Let $`S=\sum_{j=0}^k K_j`$, with radii $`a_i\sum_{j=0}^k\rho_i^{t_j}`$. Under the adjacent gap condition in (2), each $`K_j\cap K_{j+1}`$ has log product at least $\mu(K)-b/2$, by scaling out $`\alpha^{t_j}`$. Thus for rounding in every such intersection we may use

~~~math
             \delta_0=10r^{3/2}\exp(-(\mu(K)-b/2)/r).
~~~

Then

~~~math
     (1-2\delta_0)S\cap O\ \subseteq\ \sum_{j=0}^k(K_j\cap O)
                                     \ \subseteq\ S\cap O.                \tag{9}
~~~

Indeed take a lattice point in the smaller product and write it as a sum of $`y_j\in(1-2\delta_0)K_j`$. For each $`j<k`$ round the partial sum $`y_0+\cdots+y_j`$ to a point in $O$ with error in $`\delta_0(K_j\cap K_{j+1})`$. Keep the empty sum and final sum unchanged. Taking consecutive differences now puts every term in $`K_j\cap O`$, with no accumulation of errors.

A cell in $`\delta_0 K_0`$ is also contained in $`\delta_0 S`$. Comparing the outer counts in (9) with the volumes of $`(1-3\delta_0)S`$ and $`(1+\delta_0)S`$ gives a relative error $`O(r\delta_0)=O(e^{-b/(3r)})`$. This proves the sum formula uniformly even when the number of summands grows exponentially.

## The polynomial of consecutive returns

For $t\ge0$ put

~~~math
      N_t=\left|\bigcap_{j=0}^t x^j\cdot W\right|-1,\qquad
       f(z)=\sum_{t\ge0}\frac{N_t}{N_0}z^t.
~~~

Thus $f(1)$ is the mean number of consecutive visits, counting the initial point, when a uniform nonzero member is multiplied repeatedly by $x^{-1}$. For all the sets just constructed this is a polynomial. If $T$ is its degree and $\zeta$ ranges over its zeros with multiplicity, then

~~~math
 \boxed{\begin{aligned}
        TH&=b+O(r\ln d),
        \\ f(z)&=\frac1{1-e^{-H}z}+O(e^{-b/(4r)})\qquad (|z|\le1),
       \\ \min_\zeta\ln|\zeta|&=H+O_\eta(r\ln d/m),
       \\ \frac1T\sum_\zeta\left|\ln|\zeta|-H\right|
                 &\ll_\eta r\ln d/m .
 \end{aligned}}                                                        \tag{10}
~~~

Moreover their arguments become uniformly distributed. In particular the first moment $f(1)$ is bounded uniformly if and only if there is a positive lower bound on $H$ in these tests. The [construction at all sufficiently large sizes](all-integer-patterns-on-one-step-at-the-full-logarithmic-height.md#what-the-abel-limit-detects) shows why this last bound is still needed.

Indeed (4) gives $`\mu(K)\le nH-r\ln(100rR)<mH`$. Thus (8) gives $`N_m=0`$, and all later terms vanish by nesting. It gives $TH\le\mu(K)$ as well. At $t=\lfloor(\mu(K)-C r\ln d)/H\rfloor$ for a sufficiently large constant $C$, (7) gives more than one point, proving the degree estimate. Equations (2), (7) and (8) give

~~~math
       \frac{N_t}{N_0}=
         e^{-tH}\big(1+O(e^{-b/(3r)})\big)\qquad (tH\le b/2),\qquad
       \frac{N_t}{N_0}\le e^{-tH+O(r\ln d)}\qquad(t\ge0).
~~~

The subtraction of one in the early terms costs a relative error at most $\exp(-b/2+O(r\ln d))$. Summing the early errors and bounding the geometric tails proves the estimate on the closed unit disk.

To locate the nearest zero put $`\gamma=C_1 H r\ln d/b`$ with $`C_1`$ sufficiently large. On $`|z|\le e^{H-\gamma}`$ the error against the same geometric series is

~~~math
       \ll \frac{e^{-b/(3r)}+\exp(-\gamma b/(2H)+O(r\ln d))}
                        {1-e^{-\gamma}}
       =o(1)
~~~

since $`\gamma\ge C_1 r\ln d/m`$. The geometric series has modulus at least $1/2$ there. Thus every log modulus is at least $H-\gamma$. Their mean is

~~~math
        \frac{\ln(N_0/N_T)}{T}\le
        \frac{\ln N_0}T=H+O_\eta(r\ln d/m)
~~~

by the product of the roots. This proves the last two claims of (10).

For every fixed positive integer $\ell$, the first $\ell+1$ coefficients of $f(e^H z)$ tend uniformly to one. Comparing the coefficient of $z^\ell$ in the formal logarithm with that of $-\ln(1-z)$ yields

~~~math
                 \sum_\zeta(e^H/\zeta)^\ell=-1+o(1).
~~~

After division by $T$ the limit is zero. Replacing $e^H/\zeta$ by $e^{-i\arg\zeta}$ changes the average by $o(1)$ by (10), since $u\mapsto e^{-\ell u}$ has bounded derivative for $u\ge-\gamma$. Trigonometric approximation gives the assertion on arguments.
