# An integer in two consecutive return counts at a long time

## Numerical rigidity at every prime

Take an $n$-bit prime $p$ with $x$ of order at least $n$ modulo $p$. Put

~~~math
       m=\lfloor n/2\rfloor,\qquad k=\lfloor\sqrt m\rfloor,\qquad
       s=4^k,\qquad j=ms .
~~~

Write $A_h$ for the number of pairs of ordered lists of $h$ indices in $[0,m)$ with equal sums of powers of $x$, allowing repetitions. Let $M_h=A_h/m^{2h}$. Compute

~~~math
       W=-\ln M_j,\qquad
       B=2j\left(1-\frac{A_{j+1}}{m^2 A_j}\right).
~~~

**Theorem.** Fix $0<\epsilon<1$. For every sufficiently large input satisfying the single inequality

~~~math
                     M_j\ge 2^{-(1-\epsilon)m},                       \tag{1}
~~~

there is a nontorsion algebraic unit $\alpha$ reducing to $x$, of degree $d$ and log Mahler measure $H$, for which

~~~math
 \boxed{\begin{aligned}
       2\le d&\le(1-\epsilon/2)k,
       & |B-d|&\le e^{-c_\epsilon k},
       \\ W&=mH+dk\ln2+O(d\ln m).
 \end{aligned}}                                                       \tag{2}
~~~

In particular **rounding $B$ recovers the degree exactly**. The approximation to that integer is exponentially accurate in $\sqrt m$. Only the first count is used to decide if this conclusion applies. The count at the next time supplies the integer. The time here is larger than in the [earlier test](a-random-quadratic-weight-for-the-two-count-test.md#from-the-exponential-average-to-adjacent-coefficients) at $j=m$.

Take $\epsilon=1/2$ and, in (1), write $D$ for the nearest integer to $B$. Uniform exponential growth of ordinary subset sums is equivalent to the existence of $\eta>0$ such that at all sufficiently large inputs satisfying (1),

~~~math
                  \boxed{\displaystyle W-Dk\ln2\ge\eta m.}           \tag{3}
~~~

One may take $\eta=(\ln2)/q$ for some positive integer $q$. Then (1) uses $2^m A_j^2\ge m^{4j}$ and (3) uses $2^{qDk+m} A_j^q\le m^{2jq}$. The rounding in (2) does not prove (3). It separates the contribution of the degree from the term that still needs a lower bound.

## Extracting a polynomial from just the first count

Let $\Lambda$ be the lattice in $\mathbb Z^m$ killed by evaluation at $x$ modulo $p$. Put $\sigma=\sqrt s/m^2$ and $t=\ln\sigma$. Choose a greatest-rank sublattice $U$ minimizing

~~~math
         B_m(t)=\min_{U\subseteq\Lambda}
           \big(\ln\det U+(m-\mathop{\rm rank} U)t\big).
~~~

All determinants of lattices are covolumes in the span. Write $r=m-\mathop{\rm rank}U$, $J$ for the orthogonal projection of $\Lambda$ off the span of $U$, and $U^\vee$ for the dual in that span. Optimality implies

~~~math
             \lambda_1(J)\ge\sigma,\qquad
             \lambda_1(U^\vee)\ge1/\sigma ,
~~~

with shortest length infinite in rank zero. For the first inequality adjoin a lift of a nonzero projected vector. For the second compare with the kernel of a primitive dual vector. The orthogonal quotient then has length the reciprocal of the norm of that vector.

We claim that

~~~math
             \ln\det U+rk\ln2\le W+O(r\ln m+\ln j).                   \tag{4}
~~~

For Haar characters of the prime group, write $z_i$ for their values on $x^i$ and $V=m^{-1}\sum z_i$. By orthogonality $M_j=\mathbb E|V|^{2j}$. Use $|V|^{2j}\le e^{-2j(1-|V|)}$ and average the real part of the rotated mean inside this exponential over one common angle. The cost is at most $C\sqrt j$, by keeping an arc of radius $j^{-1/2}$ about the aligning angle. Using $`1-\cos(2\pi y)\ge8\|y\|_{\mathbb R/\mathbb Z}^2`$, bound the product by a periodized Gaussian with parameter $c=16s$. Its Fourier coefficients are nonnegative, and integration over the common angle only deletes terms. This gives the [Gaussian comparison](one-return-drop-controls-the-growth-of-every-larger-digit-alphabet.md#the-determinant-from-a-later-ordinary-moment) directly on the prime group,

~~~math
  M_j\ll \sqrt j\,(\pi/c)^{m/2}
                    \sum_{v\in\Lambda}e^{-\pi^2\|v\|^2/c}.
~~~

Optimality gives $`U=\Lambda\cap\mathop{\mathrm{span}}U`$ since saturation there only lowers the determinant. Group by projection to $J$. Each inner sum on a translate of $U$ is at most the centered sum, by Poisson summation. Applying the same formula on $U$ gives

~~~math
 M_j\ll \frac{\sqrt j\,(\pi/c)^{r/2}}{\det U}
     \left(\sum_{z\in J}e^{-\pi^2\|z\|^2/c}\right)
     \left(\sum_{w\in U^\vee}e^{-c\|w\|^2}\right).
~~~

A rank-$`r`$ lattice with minimum distance one has at most $(2a+1)^r$ points of norm at most $a$ by disjoint balls. On $J/\sigma$ the Gaussian exponent is $`-\pi^2\|z\|^2/(16m^4)`$ in the scaled coordinates. Its sum has log $O(r\ln m)$ by taking the ball of radius $m^3$ and then doubling the radius successively. On $\sigma U^\vee$ the exponent is $`-16m^4\|w\|^2`$, so even in rank $m$ the log is $o(1)$ by the same argument starting at radius one. This proves (4).

Since $\det U\ge1$, (1) and (4) imply $r\le(1-\epsilon+o(1))k$, and then

~~~math
                   \ln\det U+rk\ln2\le W+o(m).                       \tag{5}
~~~

Here $\ln j=O(k)$. The rank deficit $r$ is positive since $\det\Lambda=p$. At the same threshold use the analogous profiles for widths $w=m,\ldots,m+r$. Padding $U$ with zeros gives

~~~math
             B_w(t)\le B_m(t)+rt\le 2W+o(m)<\ln p .
~~~

By [nesting and equal consecutive codimensions](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the minimizing codimensions are positive and nonincreasing. They must agree at two successive widths. At the earlier width the minimizing lattice is generated by shifts of a primitive integer polynomial $G$ of degree at most $r$, with $G(0)\ne0$ and $G(x)=0\bmod p$. In particular $U$ consists of multiples of $G$.

Choose an integral basis of $U$ in increasing distinct degrees by integer row reduction. Orthogonalization leaves each leading coefficient unchanged and each residual divisible by $G$ over the reals. If $a$ is the leading coefficient of $G$, the basis leading coefficients are multiples of $a$ by Gauss's lemma. Jensen and Parseval therefore give

~~~math
                    (m-r)\ln M(G)\le\ln\det U .
~~~

By (5), $M(G)<2$, so its extreme coefficients are units. Choose a monic irreducible factor $P$ reducing to zero at $x$, of degree $d\le r$, and let $\alpha$ be a root. A cyclotomic factor of order $N$ would force $N\ge n$ from $x^N=1$, and hence $\varphi(N)\ge\sqrt{N/2}\ge\sqrt m>r$. The totient bound follows by multiplying $\varphi(\ell^b)^2/\ell^b\ge1$ over prime powers, except for the possible factor $1/2$ at $2^1$. Thus $\alpha$ is nontorsion and $d\ge2$.

Since $H=\ln M(P)\le\ln M(G)$, (5) gives $mH+dk\ln2\le W+o(m)$, and therefore

~~~math
                 d\ln(2j+2)+mH\le 2W+o(m)<\ln p .                    \tag{6}
~~~

The two list counts at the prime agree exactly with those at $\alpha$. Indeed the difference of two lists at either time has coefficient one-norm at most $2j+2$. A nonzero algebraic reading vanishing modulo $p$ would have absolute norm at least $p$, contrary to (6).

## The derivative and the leading term of the same integral

We prove a uniform estimate at **any** nontorsion algebraic unit with $H<\ln2$ and $d\le(1-\epsilon/2)k$. Let $M_h$ in this section count returns at the unit, normalized as at the prime. Put $b=d+1$ and let $T$ have as rows the $m-b$ fitting coefficient shifts of $(X-1)P$. Set

~~~math
    S=\ker_{\mathbb R}T,\qquad
    \Gamma=S\cap\mathbb Z^m,\qquad
    \mathcal V=\det\Gamma=\sqrt{\det(TT^{\mathsf T})}.
~~~

The last equality follows from complementary volumes since $T$ has a unit maximal minor by monicity. We will obtain, with a positive constant $c_\epsilon$ allowed to decrease,

~~~math
 \boxed{\begin{aligned}
    M_j&=\frac{\sqrt m}{(4\pi s)^{d/2}\mathcal V}
                     \left(1+O(e^{-c_\epsilon k})\right),
    \\ 2j(1-M_{j+1}/M_j)&=d+O(e^{-c_\epsilon k}).
 \end{aligned}}                                                        \tag{7}
~~~

The relative error in the first line by itself would not justify the second. We estimate the difference under the integral.

Take a Haar character $\chi$ of $\mathbb Z[\alpha]$ and add an independent uniform angle $\phi$ in radians to all the arguments of $\chi(\alpha^i)$. Let $y_i$ be the resulting angles modulo $2\pi$ and put

~~~math
       c(y)=m^{-1}\sum_{i\lt m}\cos y_i,\qquad
       Z_h=\mathbb E c(y)^{2h}=\beta_h M_h,\qquad
       \beta_h=4^{-h}\binom{2h}h .
~~~

Indeed the common rotation gives the even cosine moment and then character orthogonality counts the returns. The joint law is Haar on the kernel of $T$ modulo $2\pi$. The integer characters trivial on the image are exactly the polynomials vanishing at both $1$ and $\alpha$. These are the row lattice by monic division since $P(1)\ne0$.

In the principal cube $[-\pi,\pi)^m$, the Haar integral is the sum of Euclidean integrals on the slices $Ty=2\pi v$ for integer $v$, all with common multiplier $C=((2\pi)^b\mathcal V)^{-1}$. Indeed $T\mathbb Z^m=\mathbb Z^{m-b}$ by the unit minor. Thus the kernel is $S/(2\pi\Gamma)$, and cutting a fundamental region into the cube gives these slices. Translation by $\pi\mathbf1$ exchanges the two signs of $c(y)$, so we double the integral on $c(y)\ge0$ for both $Z_j$ and $j(Z_j-Z_{j+1})$.

Write $`u=s\|y\|_2^2`$, $\rho=2/\pi^2$ and $G_0=(\pi/s)^{b/2}$. On the positive side $c(y)^{2j}\le e^{-2\rho u}$. Every nonzero slice has squared distance from zero at least $`4\pi^2\|v\|^2/\|T\|_{\rm op}^2`$, and by convolution and the root factorization of $P$,

~~~math
             \|T\|_{\rm op}\le 2\|P\|_1\le2^{d+1}e^H .
~~~

Hence $`s/\|T\|_{\rm op}^2\gg 2^{\epsilon k}`$. Using half of the exponential to bound the distance and integrating the other half on the entire affine plane, the total from nonzero slices divided by $G_0$, before multiplying by $2C$, is at most

~~~math
     j\rho^{-b/2}
        \left[\left(\sum_{a\in\mathbb Z}
               e^{-8sa^2/\|T\|_{\rm op}^2}\right)^{m-b}-1\right]
                   =O(e^{-m}).
~~~

Here the factor $j$ allows for insertion of $j(1-c(y)^2)$. On the zero slice discard $u>m$ at cost at most $j\rho^{-b/2}e^{-\rho m}$ relative to $G_0$. The ball $u\le m$ lies wholly in the cube with $c(y)>0$. On it Taylor expansion, using $`\sum y_i^4\le\|y\|_2^4`$, gives

~~~math
        2j\ln c(y)=-u+O(u^2/s),\qquad
        j(1-c(y)^2)=u+O(u^2/s).
~~~

The integral of $e^{-u}$ over $S$ is $G_0$, and the Gaussian mean of $u$ is $b/2$. Truncation at $m$ in either Gaussian integral costs an exponentially small relative error, for instance by retaining half the exponent. Thus

~~~math
   Z_j=2 C G_0(1+O(e^{-c_\epsilon k})),\quad
   j(Z_j-Z_{j+1})=2 C G_0(b/2+O(e^{-c_\epsilon k})).
~~~

All polynomial factors from the errors $O(m^3/s)$ can be absorbed. Finally $\beta_j=(\pi j)^{-1/2}(1+O(1/j))$ and $\beta_{j+1}/\beta_j=1-1/(2j+2)$. Dividing by these factors proves (7), removing exactly one dimension to within the stated error.

## What the integer removes

The [shift volume identity](the-volume-gained-by-appending-a-short-block-of-powers.md#bounding-both-parameters-by-one-gram-increment) and elementary norm bounds give

~~~math
           (m-b)H\le\ln\mathcal V\le mH+\tfrac b2\ln m .               \tag{8}
~~~

For the lower bound orthogonalize the monic shifts as before. For the upper bound use the power basis modulo the monic polynomial $(X-1)P$. The volume is that of the rows of the power columns through $m-1$ by complementary volumes. Passing to the distinct roots multiplies it by the absolute Vandermonde determinant, at least one by the nonzero integer discriminant. The row at $\beta$ has norm at most $\sqrt m\max(1,|\beta|^m)$. This proves (8).

Combining (6)–(8) proves (2). In fact the following one-sided bound uses only the rounded integer $D$ and the return count,

~~~math
      \boxed{\displaystyle
       H\le\frac{W-Dk\ln2+\tfrac12\ln m}{m}
              \le H+\frac{D\ln(4\pi)+(D+1)\ln m+1}{2m}.}              \tag{9}
~~~

Indeed the middle numerator is $\ln\mathcal V+\tfrac d2\ln(4\pi)+O(e^{-c_\epsilon k})$. For $d\ge2$, $\tfrac d2\ln(4\pi)-(d+1)\ln2$ is bounded below by a positive absolute constant. In particular one occurrence below a proposed gap for the middle expression gives a unit below that gap, once the theorem applies.

## The exact limiting target

Let $`h_*`$ be the infimum of log Mahler measures of nontorsion units. Then

~~~math
  h_*=\liminf_{\substack{p\to\infty,\ \mathop{\mathrm{ord}}_p x\ge n
                            \\ M_j\ge 2^{-m/2}}}
                     \frac{W-Dk\ln2+\tfrac12\ln m}{m}.               \tag{10}
~~~

The lower bound follows from (9). For the upper bound it suffices to realize every fixed unit with $H<(\ln2)/2$, since $X^3-X-1$ gives one such unit. Indeed that irreducible cubic has a single real root between $1$ and $\sqrt2$, with the conjugate pair of modulus less than one.

Take arbitrarily large primes at which the minimal polynomial $P$ of the fixed unit has a root $x$. Such primes exist by evaluating $P$ at multiples of the product of any finite set of primes. The values are coprime to that set since $P(0)=\pm1$, and have unbounded absolute value. For $1\le a<n$, the nonzero norm of $\alpha^a-1$ has log at most $d\ln2+aH<\ln p$ eventually. Thus the order requirement holds. The left side of (6) is $mH+o(m)$ at fixed degree, so both counts transfer. By (7)–(8), $W/m\to H$, the input meets (1) with $\epsilon=1/2$, and $D=d$ eventually. This proves (10).

For completeness, $`h_*>0`$ is equivalent to the desired uniform exponential growth. Failure of growth supplies units with $H\to0$ by the [ordinary return reduction](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#the-single-comparison-at-time-equal-to-the-width). Conversely the binary sums at the prime for the fixed unit just considered come from at most $\exp(nH+O_\alpha(\ln n))$ sums at that unit, by bounding each conjugate coordinate and subdividing into boxes of diameter less than one in each embedding. No box contains two readings by integrality of the nonzero norm of their difference. Thus $`h_*=0`$ precludes uniform exponential growth. This proves the equivalence in (3) by (10). A positive lower bound there remains open.

## Fixing just one entry in the next list

Let $M_{j+1}^{(i)}$ be the probability of return when the last index of the first list is **fixed** at $i\in[0,m)$ and the remaining $2j+1$ indices are independently uniform. Under (1) there is a rational expression giving the end contribution directly. Put

~~~math
                E_i=4s\left(1-\frac{M_{j+1}^{(i)}}{M_j}\right).
~~~

For $i=0$ and $i=m-1$ we have

~~~math
 \boxed{\displaystyle
          1-e^{-2H}+\frac{d-1}{m}-O(e^{-c_\epsilon k})
           \le E_i\le 1-e^{-2H}+O(d\ln m/m).}                         \tag{11}
~~~

Consequently a uniform positive lower bound on **just $E_0$** under $M_j\ge2^{-m/2}$ is also equivalent to uniform exponential growth. In fact its lower limit is $`1-e^{-2h_*}`$ by (9)–(10). This test uses the first count and one count with a prescribed entry. It does not require rounding.

To prove (11), let $P_S$ be orthogonal projection onto the real space $S$ from the integral proof, with diagonal $p_i$. The same norm transfer (6) works after prescribing an entry. Integrating over the common angle yields

~~~math
       \mathbb E\big(c(y)^{2j+1}\cos y_i\big)
                          =\beta_{j+1} M_{j+1}^{(i)} .
~~~

Indeed after alignment the sine term integrates to zero, and what remains is the mean of $|V|^{2j}\Re(z_i\bar V)$ times $\beta_{j+1}$, where $z_i=\chi(\alpha^i)$ and $V$ is their mean. With $`u=s\|y\|^2\le m`$,

~~~math
         4s(1-c(y)\cos y_i)=2u/m+2s y_i^2+O(u^2/s).
~~~

This insertion is invariant under translation by $\pi\mathbf1$ and bounded by $8s$ everywhere. The discarded terms in the proof of (7) therefore still cost $O(e^{-c_\epsilon k})$ after normalization. The Gaussian means of $u$ and $y_i^2$ are $b/2$ and $p_i/(2s)$, respectively. We obtain

~~~math
  4s\left(1-\frac{\beta_{j+1}M_{j+1}^{(i)}}{\beta_j M_j}\right)
         =b/m+p_i+O(e^{-c_\epsilon k}).
~~~

Since $\beta_{j+1}/\beta_j=1-1/(2j+2)$, this gives the uniform formula

~~~math
                    E_i=p_i+\frac{d-1}{m}+O(e^{-c_\epsilon k}).       \tag{12}
~~~

For a width $a\ge b$, write $L_a$ for the log volume of the $a-b$ shifts of $(X-1)P$. At either endpoint, the determinant lemma on the power columns gives $p_i=1-\exp(-2(L_m-L_{m-1}))$. Deleting the first or last column gives the same determinant since multiplication by $X$ has determinant of modulus one. The volume increments are nonincreasing by multiplying a monic candidate by $X$. They are at least $H$ by orthogonalization. Thus (8) gives

~~~math
          H\le L_m-L_{m-1}\le L_m/(m-b)=H+O(d\ln m/m).
~~~

This proves (11). Averaging (12) over all sites instead uses $\sum p_i=b$ and returns the degree estimate.

## A product of two integers at the last crossing

Keep $\epsilon=1/2$. For $a\ge k$ set $j_a=m4^a$ and let

~~~math
                A=\max\{a\ge k:M_{j_a}\ge2^{-m/2}\}.
~~~

The set contains $k$ under (1). It has a maximum since $M_h$ decreases to $1/p$ by character orthogonality and distinctness of the powers. Uniformly,

~~~math
      \boxed{\displaystyle
            \frac{DA}{m}=\frac12-\frac{H}{\ln2}
                               +O(D\ln m/m).}                         \tag{13}
~~~

The degree $D$ can be obtained by rounding the adjacent ratio at **either** $j_k$ or $j_A$. Thus the remaining gap can also be stated as a uniform proportional saving in the integer inequality $2DA\le m$. More precisely, for some $\delta>0$ one needs $2DA\le(1-\delta)m$ at every sufficiently large input with (1). The upper limit of $2DA/m$ is exactly $`1-2h_*/\ln2`$ by (9)–(10).

For the proof put $a_0=(m/2-mH/\ln2)/d$. By (2), $a_0\ge k-O(\ln m)$. For any fixed sufficiently large $C$, all indices from $k$ through $\lceil a_0+C\ln m\rceil$ satisfy

~~~math
             d\ln(2j_a+2)+mH\le m\ln2-mH+O_C(d\ln m)<\ln p.
~~~

Both counts therefore still agree with those at the **same** unit. Estimate (7) holds uniformly on this range after replacing $s$ by $4^a$. Indeed the distance bound only improves, $\ln j_a=O(m)$ and for the zero slice one can truncate at $u=m^2$ instead of $m$ so that the discarded integral still beats the factor $j_a$. The Taylor error is still exponentially small in $k$. Hence

~~~math
  -\ln M_{j_a}=mH+da\ln2+O(d\ln m),\qquad
       2j_a(1-M_{j_a+1}/M_{j_a})=d+O(e^{-c k})
~~~

with absolute constants in the first error, by (8). The upper index exceeds the return cost threshold when $C$ is sufficiently large. At $\lfloor a_0-C\ln m\rfloor$ the return cost is below threshold if that index is at least $k$. Otherwise use $A\ge k$. Monotonicity gives $A=a_0+O(\ln m)$ and proves (13). The uniform proportional saving remains open.

### A positive saving with degree dependence

At the last index, the proof of (9) gives $mH\le -\ln M_{j_A}-DA\ln2+\tfrac12\ln m$. In particular

~~~math
       m-2DA\ge\frac{2mH-\ln m}{\ln2}
        \gg m\left(\frac{\ln\ln(4D)}{\ln(4D)}\right)^3 .             \tag{14}
~~~

For the last inequality use the [angular energy estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md). For $H$ small it gives $\ln D\gg H^{-1/3}\ln(1/H)$, since the discriminant is a nonzero integer. This implies $H\gg(\ln\ln(4D)/\ln(4D))^3$ by inversion, and for $H$ bounded below the same inequality is immediate. As $D\le\sqrt m$, the resulting bound on $mH$ absorbs $\ln m$. Thus (14) forces a growing integer deficit even when $D$ varies. The unresolved point is to make that deficit a fixed fraction of $m$.
