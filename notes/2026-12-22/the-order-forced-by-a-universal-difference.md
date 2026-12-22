# The order forced by a universal difference

Use the [binary words and balanced signs](one-difference-represents-every-word-on-a-short-progression.md#one-missing-target-would-suffice)

~~~math
 A_n(x)=\left\{\sum_{i=0}^{n-1} b_i x^i:b_i\in\{0,1\}\right\},\qquad
 D_N(y)=\left\{\sum_{j=0}^{N-1}\sigma_j y^j:
                   \sigma_j\in\{-1,1\},\ \sum_j\sigma_j=0\right\}.
~~~

Let $p$ be a prime of bit length $n$, let $x$ have order above $p^{1/3}$ and let $r\ge2$ divide $n$. Write $N=n/r+B$ with $B\ge0$ integral. Consider a sequence of containments

~~~math
                     x^a(1-x^s)A_n(x)\subseteq D_N(x^r)             \tag{1}
~~~

with $a\ge0$, $s\ge1$, $a+s=o(n)$ and $r(B+1)\ln n=o(n)$. The stride may grow. Put

~~~math
           u=\frac r{2^{\nu_2(r)}},\qquad
           g=\gcd(s,uN),\qquad v=\gcd(s,u).
~~~

For all sufficiently large inputs there is a monic irreducible unit polynomial $P$ vanishing at $x$ modulo $p$, with nontorsion root $\alpha$, degree $d$ and $H=\ln M(P)$, such that

~~~math
 \boxed{\displaystyle
        (X^v-1)\overline P\mid X^g-1\ \text{in }\mathbb F_2[X],
        \qquad
        \frac{d\ln5}{4}\le gH
              \le \frac{g}{r}(\ln2+o(1)).}                        \tag{2}
~~~

In particular $g\ge d+v$. The size restriction applies to a **common divisor** even for very large shifts. A bounded $g$ leaves only finitely many possible $P$ and strides, uniformly in the lengths. Indeed $d\le g-1$, the second bound controls $r$, and the coefficient magnitudes are at most $2^d e^H$ by expanding the product over the roots.

In fact the **odd part** of $g$ satisfies

~~~math
          \boxed{\displaystyle
           g_{\rm odd} H\ge \frac{\ln17}{8},
         \qquad g_{\rm odd}\ge
               \left(\frac{\ln17}{8\ln2}-o(1)\right)r .}           \tag{3}
~~~

The constant exceeds $1/2$. Thus $g$ can never be a power of two, even at stride two. At any even stride $u\le r/2$, so $s$ and $N$ must have a common odd prime factor. This remains necessary however large their common power of two.

In fact when $r\to\infty$,

~~~math
            g_{\rm odd}\ge
           \left(\frac{\ln5}{8(\ln2)^2}-o(1)\right)r\ln r .
~~~

For an **arbitrary nonzero scalar** in place of $x^a(1-x^s)$, both odd-part bounds still hold with $`(uN)_{\rm odd}`$ in place of $`g_{\rm odd}`$. Thus at even strides an output length which is a power of two is impossible for any choice of scalar.

A further restriction keeps the full cost of the stride. Let $`Q_j`$ be the minimal polynomial of $\alpha^j$ for $j\mid r$, let $O=\mathbb Z[\alpha]$, $`O_r=\mathbb Z[\alpha^r]`$, and put

~~~math
                J=|Q_r(1)|[O:O_r]^2,\qquad J_u=|Q_u(1)|.
~~~

These indices and norms are finite and nonzero. With $(t,L)=(s,J)$ or $`(g,J_u)`$ we have

~~~math
 \boxed{\displaystyle
       \cosh(tH)\ge (1+L^{2/d})^{d/2},\qquad
       \cosh(2tH)\ge (1+4L^{2/d})^{d/2}.}                          \tag{4}
~~~

## Lifting the whole containment

For this step allow **any** nonzero scalar $c$ with $`cA_n(x)\subseteq D_N(x^r)`$. Put $`A=A_n(x)`$ and $`W=A_{n/r}(x^r)`$. The unrestricted sign outputs form a translate of twice the binary readings of length $N$ at $x^r$, with two acting by scalar multiplication. Consequently

~~~math
          |W+xW|\le |A|\le 2^B |W|,\qquad |A|\le 2^N .
~~~

Here $W+xW\subseteq A$ since $r\ge2$. Symmetry of $W$ up to translation and Ruzsa's triangle inequality with intermediate set $-xW$ give $`|W+W|\le 2^{2B}|W|`$. The set $cA$ fits into at most $2^B$ translates of the scalar dilate $2W$. Hence

~~~math
                       |A+A|\le 2^{4B}|A|.                         \tag{5}
~~~

We claim that the lift can be chosen with

~~~math
         H\le \frac{\ln|A|}n+O\left(\frac{(B+1)\ln n}n\right)
             \le\frac{\ln2}r+O\left(\frac{(B+1)\ln n}n\right),
                  \qquad d=O(B+1).                                 \tag{6}
~~~

Moreover all relations with coefficients of absolute value at most three up to degree $n+o(n)$ lift exactly.

Here are the details of the varying parameters in this claim. Take $`K=2^{\lceil C\log_2 n\rceil}`$ for a sufficiently large absolute constant $C$. With $K\cdot A$ denoting the ordinary sum of $K$ copies, the [binary digit-place estimate](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md#choosing-the-slope-from-the-binary-observations) and (5) give

~~~math
     S=\ln|K\cdot A|\le \ln|A|+O_C(B\ln n).
~~~

Indeed one may use $2K-1$ copies for the upper bound since $0\in A$. For $h\le n$ take the lattice of integer polynomials of degree below $h$ vanishing at $x$ modulo $p$. In this lattice choose a sublattice $`M_h`$ minimizing

~~~math
              \ln\det M_h+\ln(K/n^3)\,D_h,
              \qquad D_h=h-\mathop{\mathrm{rank}}M_h,
~~~

breaking ties by greatest rank and using covolume in the span. The [fiber estimate (6)](../2026-12-21/rigidity-for-the-two-sumsets-at-one-prime.md#a-bound-for-every-fiber-of-the-digit-box) gives

~~~math
                \ln\det M_h+D_h\ln K
                         \le S+C_0(D_h+1)\ln n .
~~~

The constant $`C_0`$ is absolute. The proof there only uses $h\le n$, packing with separation $K/n^3$ and covering in the minimizing span with radius $O(K/n^2)$. Neither the bit length nor the stride enters this estimate. Taking $`C>C_0+10`$ gives $`D_h=o(n)`$ and $`\ln\det M_h\le S+C_0\ln n<\ln p`$ uniformly. Each $`M_h`$ is saturated in the kernel by minimality and hence also in $\mathbb Z^h$, since the remaining saturation index divides $p$ and is less than $p$.

Apply the [consecutive equal codimension argument](../2026-12-21/rigidity-for-the-two-sumsets-at-one-prime.md#one-polynomial-for-every-digit-equality) on the upper half of the widths. There the ranks are positive, the codimensions decrease weakly, and at the last tie with upper width $w$ and $`D=D_w`$ one has $n-w\le D$. The lattice at that width consists of the fitting shifts and their integer combinations for a primitive polynomial $F$ of degree $D$ with nonzero extreme coefficients, vanishing at $x$. In particular

~~~math
       (n-2D)\ln M(F)\le (w-D)\ln M(F)
                   \le \ln\det M_w
                   \le S+C_0\ln n-(C-C_0)D\ln n .
~~~

The middle inequality follows by orthogonalizing the shifts and applying Jensen and Parseval to each monic multiplier of $F$. First $\ln M(F)\le(\ln2)/2+o(1)$, so both extreme coefficients are units. Then moving the $2D\ln M(F)$ term to the right gives

~~~math
                 n\ln M(F)+4D\ln n\le S+C_0\ln n.                  \tag{7}
~~~

Take a monic irreducible factor $P$ vanishing at $x$. It cannot be cyclotomic, since a cyclotomic polynomial of degree at most $n$ has order at most $2n^2$ by $\varphi(m)^2\ge m/2$. This is smaller than the order of $x$. Equation (7) gives the height bound (6). A polynomial $f$ of the stated length and height with $f(\alpha)\ne0$ has log absolute norm at most

~~~math
                 (n+o(n))H+d\ln(4n)<\ln p
~~~

by (7), so it cannot vanish at $x$. The converse is immediate by reduction. This proves the claim on relations.

In particular (5) holds for the binary readings at $\alpha$ as well. To see the degree bound directly, delete the first $d$ powers from the binary set at $\alpha$, leaving a set $V$ of at least $`2^{-d}|A|`$ points. The deleted positions supply a cube on an integral basis. The [discrete cube inequality](../2026-12-12/what-one-ordinary-doubling-reveals-about-the-rank-of-local-binary-returns.md#reserving-a-cube-while-keeping-the-other-endpoints) applied to the full set and $V$ with this cube gives $`|A+A|^{1/d}\ge |A|^{1/d}+|V|^{1/d}`$. Thus $(3/2)^d\le2^{4B}$, proving (6).

The sum of two outputs minus a third, and one output multiplied by $\alpha$ minus another, are covered by the relation bound since $rN=n+rB=n+o(n)$. Thus [lifting along edges](the-sharp-padding-cost-for-an-entire-digit-alphabet.md#lifting-the-scalar-one-edge-at-a-time) identifies $c$ with a unique value $`c_0`$ in $`D_N(\alpha^r)`$ and gives $`c_0A_n(\alpha)\subseteq D_N(\alpha^r)`$. For (1), comparison with the single input $1$ gives $`c_0=\alpha^a(1-\alpha^s)`$ by the same bound. The field generated by $\alpha^r$ contains both $`c_0`$ and $`c_0\alpha`$, so it is the full field. In particular $`Q_j`$ has degree $d$ for every divisor $j$ of $r$.

## Two congruences and their common order

Put $\beta=\alpha^r$ and $\delta=\alpha^u$. Comparing the readings of each basis vector with a balanced representation of zero gives

~~~math
                (1-\alpha^s)O\subseteq2(\beta-1)O_r ,
~~~

since multiplication by $\alpha^a$ preserves $O$. By the [trace dual computation (5)–(6)](the-sharp-padding-cost-for-an-entire-digit-alphabet.md#the-lattice-forced-by-the-stride),

~~~math
         \alpha^s-1\in 2(\beta-1)\frac{Q_r'(\beta)}{P'(\alpha)}O ,
          \qquad
         \left|\mathop{\mathrm{Norm}}
          \left((\beta-1)\frac{Q_r'(\beta)}{P'(\alpha)}\right)\right|=J.  \tag{8}
~~~

In particular the order of $\alpha$ in the units of the quotient by the displayed ideal divides $s$.

Now take the balanced zero word by itself. Its sign polynomial is divisible over the integers by $`(X-1)Q_r(X)`$. Reducing modulo two yields

~~~math
                     (X-1)^2\overline Q_r(X)\mid X^N-1 .
~~~

We have $`\overline Q_r=\overline Q_u`$ since the roots of $`Q_r`$ are the corresponding roots of $`Q_u`$ raised to the power $r/u$, a power of two. Each elementary symmetric coefficient reduces to the corresponding coefficient of $`Q_u`$ raised to the power $r/u$ by Frobenius. Evaluating the resulting geometric sum at $\delta$ gives

~~~math
             \alpha^{uN}-1\in 2(\delta-1)O .
~~~

Also $\alpha^s-1\in2(\delta-1)O$ because $u\mid r$. Bézout on the two exponents, using invertibility of $\alpha$, gives

~~~math
             \alpha^g-1\in2(\delta-1)O .                            \tag{9}
~~~

As $v\mid g$ and $v\mid u$, division by $\alpha^v-1$ gives an element of $2O$. Now $`O/2O=\mathbb F_2[X]/(\overline P)`$, proving the polynomial divisibility in (2).

## Paired norms

Let $z=\alpha^t$ and suppose $z-1\in 2bO$ with $b\in O$ of absolute norm $L>0$. Then $z+1\in 2O$, $z^2-1\in4bO$, and $z^2+1\in 2O$. All four elements are nonzero. Write $`w_i=t\ln|\alpha_i|`$ over the conjugates, so the positive and negative parts of the list each sum to $tH$ in magnitude. For $k=1,2$, Hölder and the parallelogram identity give

~~~math
 \begin{aligned}
   1+4^{k-1}L^{2/d}
      &\le \frac{|\mathop{\mathrm{Norm}}(1-z^k)|^{2/d}
                   +|\mathop{\mathrm{Norm}}(1+z^k)|^{2/d}}4
      \\ &\le\left(\prod_{i=1}^d\frac{1+e^{2kw_i}}2\right)^{1/d}
       =\left(\prod_{i=1}^d\cosh(kw_i)\right)^{1/d}
       \le \cosh(ktH)^{2/d}.
 \end{aligned}
~~~

The last inequality combines the two signs separately by $\cosh(a+b)\ge\cosh a\cosh b$ for nonnegative $a,b$. Taking (8) and (9) proves (4), since $\delta-1$ has absolute norm $`J_u`$. Using $`J_u\ge1`$ and $\cosh(2gH)\le e^{2gH}$ proves the remaining part of (2).

## Removing every power of two from the order

Write the order of $\alpha$ in $(O/2O)^\times$ as $\rho=2^e q$ with $q$ odd. It divides $g$ by (9). We show $qH\ge(\ln17)/8$. If $e=0$, take $t=q$ and $b=1$ in the paired norms to get $qH\ge d(\ln5)/4$, which suffices.

For $e>0$ let $M=2^{e-1}$. Then $\overline P$ divides $(X^q-1)^{2M}$ but does not divide $(X^q-1)^M$. Thus some irreducible factor of $X^q-1$ has multiplicity greater than $M$ in $\overline P$, since $X^q-1$ is squarefree in characteristic two. In particular $d>M$.

Each of the two integral multiplication matrices on $O$ for $\alpha^{Mq}\pm1$ has nullity at least $M$ modulo two. Indeed the nullity on $`\mathbb F_2[X]/(\overline P)`$ is the degree of the gcd with $(X^q-1)^M$, by cancelling that gcd in the kernel condition. Each determinant is therefore divisible by $2^M$, as is seen by integral row reduction modulo two. Multiplying gives

~~~math
         |\mathop{\mathrm{Norm}}(\alpha^\rho-1)|\ge 2^{2M}.
~~~

Set $`w=2M/d<2`$. Apply the paired norms with $t=\rho$ and $b=(\alpha^\rho-1)/2\in O$, so $L\ge 2^{2M-d}$. This gives

~~~math
           qH\ge \frac{\ln(1+4L^{2/d})}{4w}
               \ge \frac{\ln(1+2^{2w})}{4w}
               > \frac{\ln17}{8}.
~~~

For the last step the function equals $(\ln2)/2+\ln(1+2^{-2w})/(4w)$ and decreases on the positive axis. As $`q\mid g_{\rm odd}`$, this proves (3).

The same argument works for any nonzero scalar, using $\alpha^{uN}-1\in 2O$ from the balanced zero word. This gives $\rho\mid uN$ directly.

## A logarithmic gain in the odd part

Let $m$ be the largest multiplicity of an irreducible factor of $\overline P$, and choose such a factor of degree $f$. Then $`m\le 2^e<2m`$, including $e=0$. Let $\ell$ be the multiplicative order of a root of that factor in $`\mathbb F_{2^f}`$, so $`\ell<2^f`$. Put $Y=\alpha^{\ell 2^e}$. For every $j\ge0$ the norm of each $1\pm Y^{2^j}$ is divisible by $2^{fm}$. Indeed the corresponding polynomial modulo two is divisible by the chosen factor to multiplicity at least $m$, and the same nullity estimate applies.

Set $k=\lceil d/(fm)\rceil$. Multiply $1-Y$ and the $k$ factors $1+Y^{2^j}$ for $`0\le j<k`$. Their product gives

~~~math
             2^{(k+1)fm}\le |\mathop{\mathrm{Norm}}(1-Y^{2^k})|
                         \le 2^d\exp(\ell 2^{e+k} H).
~~~

Since $kfm\ge d$ and $`2^e<2m`$, we have $H\ge f(\ln2)2^{-1-f-k}$. Write $D=d/m$. Then $1\le f\le D$ and $f+D/f\le D+1$, so

~~~math
                H\ge(\ln2)2^{-D-3},
                \qquad D\ge\log_2(1/H)-O(1).
~~~

The paired norms with $t=\rho$ and $b=1$ imply $\rho H\ge d(\ln5)/4$. Consequently

~~~math
              qH\ge\frac{\ln5}{8}D
                    \ge\frac{\ln5}{8\ln2}\ln(1/H)-O(1).
~~~

Together with (6) this proves the claimed gain as $r\to\infty$, for either scalar condition. In particular $`\gcd(s,N)_{\rm odd}`$ must tend to infinity in (1) along any sequence of growing strides, because $`g_{\rm odd}\le u\gcd(s,N)_{\rm odd}`$ and $u\le r$.

## Factorial widths

For fixed $r,B,s$ at $n=j!$ and all large $j$, the common divisor in (2) is just $\gcd(s,uB)$. For the [prescribed padding](one-difference-represents-every-word-on-a-short-progression.md#back-to-one-prime-cycle) $B=\lfloor\sqrt j\rfloor!$, the same identity holds simultaneously for all $s\le j$ and fixed $r$, since $s\mid n/r$. In particular any prime factor of $s$ larger than $\sqrt j$ disappears from $g$ once $\sqrt j>r$. Such a shift can only work with $g\le\sqrt j$.

For a growing stride a further consequence of (2) and the [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) is

~~~math
                 r\le\left(\frac{4\ln2}{9}+o(1)\right)
                              \left(\frac{\ln g}{\ln\ln g}\right)^3 .
~~~

Indeed $H\to0$ forces $d\to\infty$ by finiteness at bounded degree and measure. Use the degree estimate with $\ln d$ and then $`d<g`$, since $\ln\ln d/\ln d$ decreases eventually. These exclusions leave the case of arbitrarily large common orders at a fixed stride open.
