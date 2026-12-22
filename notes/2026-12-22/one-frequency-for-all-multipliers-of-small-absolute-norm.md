# One frequency for all multipliers of small absolute norm

There is a frequency for which alignment has an exact divisibility
test. It applies simultaneously to every interval of a given length
and to every multiplier in a large coefficient box. In particular a
small absolute norm excludes a multiplier even when its polynomial
uses the entire word.

## The test and the norm cutoff

Let $\beta$ run through nontorsion algebraic units with minimal polynomial
$P$, degree $d$, $O=\mathbb Z[\beta]$ and $H=\ln M(P)\to0$. Take lengths
$m\le W$ with $W\to\infty$ and $d\ln(3m)=o(m)$. Write $N$ for the
field norm from $\mathbb Q(\beta)$ to $\mathbb Q$. There is a rational
prime $K$ with

~~~math
       \ln K^d=mH+d\left(10\ln W-\tfrac12\ln m\right)+o(d).           \tag{1}
~~~

For each $W$-bit prime $p$ and each root $x$ of $P$ modulo $p$ there
is a single $`\xi\in\mathbb F_p^\times`$ with the following property.
Take **any** integer polynomial $g$ of degree less than $W$ with
$`\sum_j |g_j|\le p^{1/(2d)}`$, and any interval $J\subset[0,W)$ of at
least $m$ consecutive integer sites. Then

~~~math
 \boxed{\displaystyle
    \max_{i\in J}\left\|\frac{\xi g(x)x^i}{p}\right\|
              \le W^{-10}
      \quad\Longleftrightarrow\quad
                      g(\beta)\in KO.}                              \tag{2}
~~~

Here the norm signs on the left denote distance to the nearest integer.
If the right side holds, the maximum is at most $W^{-12}$, even on
the full word. In particular **every** multiplier with

~~~math
                    0\lt |N(g(\beta))|\lt K^d
~~~

misses alignment at this frequency. The cutoff in terms of norm alone
is exact for this witness. The constant polynomial $g=K$ is allowed
eventually, since $d\ln W=o(W)$ and $mH=o(W)$, and has norm $K^d$.
It aligns. The condition on $d\ln W$ follows from the one at $m$ by
monotonicity of $\ln(3u)/u$.

### Beyond equal lengths

For $g$ supported in any interval of length $a$ with
$`\sum_j |g_j|\le L`$, we have

~~~math
                  |N(g(\beta))|\le L^d e^{(a-1)H}.                   \tag{3}
~~~

Indeed factor out the first power, a unit, and use the bound
$`L\max(1,|z|)^{a-1}`$ at every conjugate $z$. Thus if $m$ is a fixed
positive fraction of $W$ and $`|g_j|\le W^\kappa`$ with fixed
$0\le\kappa\lt 17/2$, every nonzero field multiplier misses alignment
simultaneously on all the indicated intervals whenever

~~~math
             (a-m)H\le(17/2-\kappa-\epsilon)d\ln W                  \tag{4}
~~~

for any fixed $\epsilon>0$ and all sufficiently late inputs. Here
$L\le W^{1+\kappa}\le p^{1/(2d)}$. This extends the
[interval length estimate](how-many-powers-are-needed-to-align-a-frequency-on-chosen-intervals.md#the-exact-count-of-multipliers)
to some lengths $a>m$. For signed differences of two $s$-sets one can
instead take $L=2s$ in (3).

There is also a count for larger $a$. Fix the supporting interval,
take $L\le p^{1/(2d)}$ and put $\Lambda=L^d e^{(a-1)H}/K^d$. The number
of distinct nonzero aligned field multipliers is zero for $\Lambda\lt 1$
and at most $5^d\Lambda$ otherwise. Indeed after removing the common
initial power and dividing by $K$ each successful reading belongs to
$O$. Its embedding bounds are the ones in (3) divided by $K$. Split
each real coordinate range, using two coordinates at each complex
pair, into $\lceil4\Lambda^{1/d}\rceil$ equal parts. Two points in
one cell have difference of absolute norm strictly less than one,
by multiplying the coordinate bounds and allowing a factor $\sqrt2$
at complex embeddings. Hence each cell gives at most one reading.

## Excluding small characters modulo a rational prime

Put $`\epsilon_W=(1+W^{-2})W^{-10}`$ and define

~~~math
               X=\frac{\exp((m-2d+1)H/d)}
                              {\sqrt m\,\epsilon_W}.
~~~

We will choose a prime $K\lt X$ with $K/X\to1$ so that every additive
character $\psi:O/KO\to\mathbb R/\mathbb Z$ satisfies

~~~math
       \max_{0\le i\lt m}\|\psi(\beta^i)\|\le\epsilon_W
                         \quad\Longrightarrow\quad\psi=0.            \tag{5}
~~~

The argument adapts the
[determinant on one orbit](../2026-12-19/one-interval-for-a-short-periodic-orbit.md#a-determinant-on-one-orbit).
We choose the denominator after fixing a common recurrence. This
handles even auxiliary factors of positive log measure.

Use the [common recurrence (2)](../2026-12-19/a-common-cyclotomic-recurrence-for-small-character-carries.md#statement)
at width $m$. In both ranges the construction
[following (6)](../2026-12-19/a-common-cyclotomic-recurrence-for-small-character-carries.md#choosing-one-multiple-whose-errors-cost-a-constant)
gives a monic integer multiple $F$ of $P$ with unit constant term,
degree $O(d\ln(3m))=o(m)$ and $\ln M(F)=o(1)$. For this application
the parameter $b$ there tends to zero and the energy of the centered
word in (5) is at most $`m\epsilon_W^2=o(1)`$. Its $P$-recurrence
holds modulo one, so the $F$-recurrence holds over the reals on all
supported rows. The choice of $F$ is independent of the word and $K$.

Remove every copy of $P$ from $F$, leaving $Q$. Then

~~~math
 \ln|\mathop{\mathrm{Res}}(P,Q)|
      \le d\deg(Q)\ln 2+\deg(Q)H+d\ln M(Q)
      =O(d^2\ln(3m)).
~~~

This follows by bounding each root difference by twice the product of
the two radii enlarged to at least one. The resultant is nonzero,
with value one if $Q=1$. Since $X\gg W^{19/2}$, the
[prime number theorem for the sum of log primes](../2026-12-21/an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#why-the-two-deficits-agree)
gives a prime $K\lt X$ avoiding this resultant with $K/X\to1$.
Indeed for every fixed $\delta\in(0,1)$ the log sum on
$((1-\delta)X,X)$ is asymptotic to $\delta X$, larger than the entire
log of the resultant. Taking the largest admissible prime suffices.
This choice gives (1) since $H=o(1)$.

Suppose (5) fails. Extend the centered rational word $`y_i`$ on the
first $m$ sites to a two-sided rational sequence by $F$. This uses
its unit ends. Its monic minimal recurrence $R$ over $\mathbb Q$
divides $F$, so $R$ has integer coefficients and unit ends. Write
$r=\deg R$. If $P\nmid R$, then $R\mid Q$ and $R(\beta)$ is a unit
modulo $KO$ by the resultant choice. On the first $m-r\ge d$ sites
the recurrence gives $\psi(\beta^iR(\beta))=0$. Multiplication by
$R(\beta)$ is invertible there, so these elements generate the entire
additive group. This contradicts $\psi\ne0$. Thus $P\mid R$, $r\ge d$
and $\ln M(R)\ge H$.

Set $u=m-r+1$ and use the Hankel matrices

~~~math
 B=(y_{i+j})_{0\le i,j\lt r},\qquad
 C=(y_{i+j})_{0\le i\lt u,\ 0\le j\lt r}.
~~~

The square matrix $B$ is nonsingular. A rational dependence of its
columns would give a smaller recurrence, since the residual satisfies
$R$ and vanishes on $r$ consecutive sites. The integer matrix $KB$
has rank at most $d$ modulo $K$. Indeed its entries modulo $K$ are
the values of the bilinear form $(v,w)\mapsto K\psi(vw)\bmod K$ on
the first $r$ powers in the $d$-dimensional algebra $O/KO$. Hence
$K^{r-d}$ divides $\det(KB)$ by integer row reduction or Smith normal
form, giving

~~~math
                         |\det B|\ge K^{-d}.
~~~

Let $V$ have rows the power basis coordinates of the first $u$
powers of $T$ modulo $R$. Then $C=VB$. The column volume of $V$ equals
the volume of the first $u-r$ coefficient shifts of $R$. Indeed
writing $V$ as an identity stacked above $D$, the shifts as rows
annihilate $V$ and have unit triangular last block. Reducing that
block to the identity gives $[-D\ I]$, with the same volume by
$\det(I+D^{\mathsf T}D)=\det(I+DD^{\mathsf T})$. Each successive
orthogonalized shift is a monic polynomial multiple of $R$, so its
Euclidean norm is at least $M(R)$ by Jensen and Parseval. Here $u>r$
eventually since $r=o(m)$. Hadamard on $C$ now gives

~~~math
     K^{-d}\exp((m-2r+1)H)
           \le \det(C^{\mathsf T}C)^{1/2}
           \le (\sqrt m\,\epsilon_W)^r .
~~~

Rearranging yields

~~~math
      K^d\ge X^d\left(\frac{e^{-2H}}{\sqrt m\,\epsilon_W}\right)^{r-d}
                      \ge X^d,
~~~

contradicting $K\lt X$. This proves (5).

## One character detects every multiple

Let $\lambda:O\to\mathbb Z$ extract the coefficient of $\beta^{d-1}$
in the power basis. Define $\chi(v)=\lambda(v)/K\bmod1$. The pairing
$(v,w)\mapsto\lambda(vw)$ is unimodular. Its matrix in that basis
has zeros before the antidiagonal and ones on it. Consequently

~~~math
          \chi(bv)=0\ \text{for all }v\in O
                       \quad\Longleftrightarrow\quad b\in KO .
~~~

Apply (5) to $v\mapsto\chi(b\beta^jv)$, using that $\beta$ is a unit.
If $\chi(b\beta^i)$ is within $`\epsilon_W`$ of zero on any $m$
consecutive sites starting at $j$, then $b\in KO$. The converse
gives exact zero on every site.

## Transferring one character to the prime

For the given $p,x$ we construct a frequency such that

~~~math
    \max_{0\le i\lt 2W}\left\|\xi x^i/p-\chi(\beta^i)\right\|
                            \lt 1/B_0,\qquad
      B_0=\left\lceil W^{12}p^{1/(2d)}\right\rceil .                 \tag{6}
~~~

Let $t=W^3$, $e(y)=\exp(2\pi\mathrm i y)$ and

~~~math
      f(y)=\left|\frac1{B_0}\sum_{j=0}^{B_0-1}e(jy)\right|^{2t}.
~~~

This polynomial has nonnegative Fourier coefficients and constant
coefficient at least $`1/(tB_0+1)`$ by Cauchy–Schwarz on the law of a
sum of $t$ uniform digits. Average over uniform $\xi$ the product
of $f(\xi x^i/p-\chi(\beta^i))$ for $0\le i\lt 2W$. In its Fourier
expansion a surviving term has $`\sum_i a_i x^i=0\bmod p`$ and
$`|a_i|\le t B_0`$. The absolute norm of $`\sum_i a_i\beta^i`$ is at most

~~~math
             (2WtB_0)^d e^{2WH}
                =\exp(\tfrac12\ln p+o(W))\lt p .
~~~

A nonzero such element reducing to zero would have norm divisible
by $p$. Therefore the relation holds in $O$, and its phase from
$\chi$ is exactly one. Keeping just the constant term bounds the
average below by $`(tB_0+1)^{-2W}`$. Outside (6) a geometric sum gives
one factor at most $4^{-t}$ and every other factor is at most one.
As $`2W\ln(tB_0+1)=O(W^2)=o(t)`$, (6) follows.

For each allowed $g$ and every $0\le i\lt W$, (6) gives

~~~math
            \left\|\xi g(x)x^i/p-\chi(g(\beta)\beta^i)\right\|
                         \le p^{1/(2d)}/B_0\le W^{-12}.
~~~

The two implications in (2) follow by the choice of $`\epsilon_W`$.
Taking $g=1$ also shows that $\xi\ne0$. The construction leaves open
how to exclude multipliers of larger norm on a fixed positive excess
of available length when $d\ln W=o(WH)$.
