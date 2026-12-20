# The signed error after rounding two consecutive return counts

## What remains in the same two counts

Take an $n$-bit prime $p$ and $x$ of order at least $n$. Put $m=\lfloor n/2\rfloor$, $k=\lfloor\sqrt m\rfloor$, $s=4^k$ and $j=ms$. Write $M_h$ for the probability that two independent lists of $h$ uniform positions in $[0,m)$, with repetitions, give equal sums of powers of $x$ modulo $p$. Suppose $M_j\ge2^{-m/2}$. Use the [integer from two consecutive counts](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime),

~~~math
              B=2j(1-M_{j+1}/M_j),\qquad D=\mathop{\mathrm{round}}(B).
~~~

For all sufficiently large inputs the cited result supplies a nontorsion algebraic unit $\alpha$ reducing to $x$ with degree $d=D\le3k/4$ and log Mahler measure $H<\ln2$. We use the same two ordinary counts throughout. Define the rational number

~~~math
          R=8s(B-D)+\frac{3D^2+8D+1}{m}.
~~~

Let $r_-,r_+$ count the conjugates strictly inside and strictly outside the unit circle, respectively.

**Theorem.** With absolute constants,

~~~math
 \boxed{\begin{aligned}
      2\tanh H-O(d^2/m)&\le R
             \\ &\le (r_-+r_+)(1-e^{-2H})+O(d^2\ln^3(m)/m).
 \end{aligned}}                                                       \tag{1}
~~~

In fact the sharper lower bound is $2\tanh H+(d-1)^2/m-O(e^{-c k})$. In particular at all sufficiently large inputs

~~~math
        R\gg \left(\frac{\ln\ln(4D)}{\ln(4D)}\right)^3.               \tag{2}
~~~

For $D^2/m=o((\ln\ln(4D)/\ln(4D))^3)$, rounding necessarily goes **downward**, with $B-D$ bounded below by an absolute positive constant times $4^{-k}(\ln\ln(4D)/\ln(4D))^3$.

If there is just one conjugate on either side of the circle, the formula becomes

~~~math
              \boxed{\displaystyle
              R=2\tanh H+O(d^2\ln(m)/m).}                           \tag{3}
~~~

This includes Salem numbers. In particular the signed error in the rounded integer gives a separate test for the Salem gap. We prove below that a fixed positive lower bound for $R$ on that class is equivalent to the gap, even using only widths $m\ge D^3$.

## The next Gaussian term

Let $P$ be the minimal polynomial of $\alpha$, let $F=(X-1)P$, and put $b=d+1$. Let $S\subset\mathbb R^m$ be the orthogonal complement of the coefficient shifts of $F$ fitting in $m$ positions. Denote the diagonal of the orthogonal projection onto $S$ by $p_i$. We first show

~~~math
                    R=\sum_{i=0}^{m-1} p_i^2+O(m^6/s).                \tag{4}
~~~

We retain a further term in the [common-angle integral (7)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#the-derivative-and-the-leading-term-of-the-same-integral). There $Z_h=\beta_h M_h$ for $h=j,j+1$, with $\beta_h=4^{-h}\binom{2h}h$. In the integral $Z_h$ averages $c(y)^{2h}$, where $c(y)=m^{-1}\sum_i\cos y_i$. The common normalization and the two equal sign contributions cancel in the ratio.

Rescale the zero slice by $`w=\sqrt s\,y\in S`$ and put $`u=\|w\|^2`$. For the integrals of $c^{2j}$ and $j(1-c^2)c^{2j}$, after discarding the other slices and $u>m$, the error relative to the main Gaussian integral is $O(e^{-c_0m})$ for an absolute $c_0>0$ by the same estimates. On $u\le m$, put

~~~math
            T(w)=\frac1{12}\sum_i w_i^4-\frac{u^2}{4m}.
~~~

Expansion of the cosine and logarithm gives

~~~math
  2j\ln c(y)=-u+\frac{T(w)}s+O(u^3/s^2),\qquad
  j(1-c(y)^2)=u-\frac{T(w)+u^2/(2m)}s+O(u^3/s^2).
~~~

Use expectation on $S$ with density proportional to $e^{-u}$. The covariance matrix is half the orthogonal projection. Thus

~~~math
     \mathbb E u=b/2,\quad \mathbb E u^2=b(b+2)/4,\quad
     \mathbb E T=\frac1{16}\left(\sum_i p_i^2-\frac{b(b+2)}m\right).
~~~

Also $`\mathop{\mathrm{Cov}}(u,T)=2\mathbb E T`$ by differentiating the expectation under $e^{-a u}$ at $a=1$, since $T$ has degree four. Dividing the integrals now gives

~~~math
   j(1-Z_{j+1}/Z_j)
     =\frac b2+\frac{\mathbb E T-\mathbb E u^2/(2m)}s
                         +O(m^6/s^2).
~~~

Indeed exponentiating the first expansion introduces an error $O((u^3+u^4)/s^2)$ relative to $e^{-u}$. The product with the insertion and the division cost at most the indicated polynomial factor. Extending the Gaussian moments past $u=m$ costs exponentially little. Finally

~~~math
          2j(1-Z_{j+1}/Z_j)
             =\frac j{j+1}+\left(1-\frac1{2j+2}\right) B .
~~~

Substituting $b=d+1$ yields (4). The correction in $R$ includes the removal of the common angle.

## A uniform comparison with the two infinite ends

Use the finite Blaschke product $U(z)=\sum_{l\ge0}u_l z^l$ with zeros at the roots of $F$ inside the disk, normalized by $u_0=e^{-H}$. In fact the product of their moduli is $e^{-H}$ since the constant term has modulus one. The coefficients are real by conjugation. Set

~~~math
                 a_i=\sum_{l>i}|u_l|^2 \qquad(i\ge0).
~~~

Define $a_i^-$ by this rule and $a_i^+$ by applying the same rule to the reciprocal polynomial. We claim that

~~~math
 \begin{aligned}
       0\le p_i-a_i^-&\ll d\ln^3(m)/m &&(0\le i\le(m-1)/2),
       \\ 0\le p_{m-1-i}-a_i^+&\ll d\ln^3(m)/m &&(0\le i\le(m-1)/2).
 \end{aligned}                                                         \tag{5}
~~~

No separation of roots enters this comparison.

Identify coefficient sequences with the Hardy space $H^2$ of square-summable Taylor coefficients. Multiplication by $U$ is an isometry since $|U|=1$ on the circle. The orthogonal complement of $UH^2$ has dimension $r_-$ and projection diagonal $a_i^-$. Indeed each elementary factor has image the functions vanishing at its zero, and the translates of $U$ are orthonormal. In particular $\sum_{i\ge0}a_i^-=r_-$.

Write $F=UO$. Here $O$ is a polynomial of degree $b$ with no zero inside the disk and $|O(0)|=e^H$. The first $m-b$ shifts of $O$ have the same Gram matrix as the corresponding shifts of $F$. For $N>b$ let $S_N^O$ be the orthogonal complement of the fitting shifts of $O$ in $N$ positions. The squared projection of $e_0$ onto this complement is

~~~math
       1-\exp(2H-2(L_N-L_{N-1}))\ll d\ln N/N
                                     \qquad(m/2\le N\le m),           \tag{6}
~~~

where $L_N$ is the log volume of the fitting shifts of $F$. In fact only the first shift of $O$ has a nonzero constant term. Project it off all later shifts, leaving length $\exp(L_N-L_{N-1})$, to get the identity. For the bound use the decreasing increments and [volume estimate (8)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#what-the-integer-removes).

For $0\le i<m$ the adjoint of multiplication by $U$ sends $z^i$ to the polynomial with coefficients $\bar u_{i-j}$ for $0\le j\le i$ and zero elsewhere. Splitting off the complement of $UH^2$ shows that $p_i-a_i^-$ is precisely the squared norm of the projection of this polynomial onto $S_m^O$. It is therefore the supremum over unit vectors $f\in S_m^O$ of

~~~math
                      \left|\sum_{l=0}^i u_l f_{i-l}\right|^2 .
~~~

For $i\le(m-1)/2$ consider the vector $g$ with $g_t=\sum_{l=0}^i u_l f_{t+i-l}$ for $0\le t<m-i$. Each translate restricted to these positions lies in $S_{m-i}^O$ by the defining orthogonality, so $g$ does as well. By polynomial multiplication and Parseval,

~~~math
                  \|g\|_2\le \sup_{|z|=1}
                           \left|\sum_{l=0}^i u_l z^l\right|\ll\ln(2m).
~~~

For the last bound convolve $U$ with $\sum_{l=0}^i e^{\mathrm i l\theta}$. This kernel has absolute value at most $\min(i+1,\pi/|\theta|)$ on $[-\pi,\pi]$. Now (6) bounds $|g_0|^2$ and proves the first line of (5). Reversing the positions proves the second.

## A convergent formula and its lower bound

Since the finite and infinite projection diagonals have sums at most $b$, replacing each finite diagonal by its corresponding end on the nearer half in the sum of squares costs $O(d^2\ln^3(m)/m)$ by (5). The omitted tails cost $O(d^2/m)$, since a decreasing sequence of sum at most $d$ is at most $d/(i+1)$ at $i$. In particular (4) gives

~~~math
  R=\sum_{i\ge0}\big((a_i^-)^2+(a_i^+)^2\big)
                       +O(d^2\ln^3(m)/m).                             \tag{7}
~~~

The maximum of either diagonal is $a=1-e^{-2H}$, proving the upper bound in (1). On the lower side use (5) in just one direction to keep the smaller error in (1).

For clarity, the [projection recurrence](../2026-12-18/the-sparse-pressure-at-maximal-projection-fourth-moment.md#the-distribution-forced-by-near-equality) gives $a_i^\pm\ge a e^{-2iH}$. Indeed for the first end the absolute off-diagonal entry between $0$ and $i>0$ is $|u_0 u_i|$. Thus $(1-a)|u_i|^2\le a a_i^-$, and $a_{i-1}^-=a_i^-+|u_i|^2\le a_i^-/(1-a)$. Apply this at both ends. Each infinite squared sum is at least $a^2/(1-e^{-4H})=\tanh H$. Already the two finite halves give

~~~math
     R\ge2\tanh H\,(1-e^{-4H\lfloor m/2\rfloor})-O(m^6/s).            \tag{8}
~~~

In fact put $q_i=a e^{-2H\min(i,m-1-i)}$. Then $p_i\ge q_i$ and $\sum_i q_i\le2$, whereas $\sum_i p_i=d+1$. Consequently

~~~math
    \sum_i p_i^2\ge\sum_i q_i^2+\sum_i (p_i-q_i)^2
       \ge\sum_i q_i^2+(d-1)^2/m .
~~~

Thus $(d-1)^2/m$ may be added to the right side of (8). In particular $B>D$ whenever $2m\tanh H\ge 2d^2+10d+1$ at sufficiently large inputs.

The [degree bound used in (14)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence) gives $H\gg(\ln\ln(4D)/\ln(4D))^3$. As $D\le\sqrt m$, (8) proves the exponential error assertion and (2). If there is just one interior root then its one-dimensional projection has exactly diagonal $a e^{-2iH}$. For this one factor the coefficient one-norm is $e^{-H}+(1-e^{-2H})/(1-e^{-H})\le3$. Thus in (5) we can replace the partial sum bound $O(\ln(2m))$ by $3$. With one exterior root also, this works at both ends, proving (3).

At reductions of any fixed Salem number with $H<(\ln2)/2$, the [arbitrarily large prime construction](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#the-exact-limiting-target) gives $D$ equal to its degree and $R\to2\tanh H$. The lower bound (8) proves the other direction of the claimed Salem criterion. The error in (7) need not tend to zero over all allowed degrees, and (2) leaves the uniform gap open.

## A strict lower bound unless a real root carries nearly all the measure

Let $h_-$ be the largest $-\ln|\xi|$ at a **real** contracting conjugate, using zero if none. Define $h_+$ by the largest $\ln|\xi|$ at a real expanding conjugate with the same convention. There are absolute positive constants $c,c_0$ for which

~~~math
   \boxed{\displaystyle
    R\ge 2\tanh H + (d-1)^2/m + c\big((H-h_-)+(H-h_+)\big)-O(e^{-c_0 k}).}        \tag{9}
~~~

Unlike the error in (7), the last error is exponentially small over the whole range. The proof needs only short initial pieces of the two ends for the strict gain.

Consider the first end and put $\gamma=e^{-H}$, $a=1-\gamma^2$, $A=a/\gamma^2$, $s_j=-u_j/(\gamma A)$ for $j\ge1$. The sequences in this paragraph are real. Put $`f=(\sqrt A\,s_j)_{j\ge1}`$ and $`f_i=(\sqrt A\,s_{i+j})_{j\ge1}`$, so $f_i$ is $f$ with its first $i$ elements deleted. As in the [Blaschke coefficient identities](../2026-12-19/stability-at-the-negative-end-of-the-cubic-defect.md#an-almost-extremal-set-of-differences), we have

~~~math
   \|f\|^2=1,\qquad t_i=\|f_i\|^2=a_i^-/a,\qquad
   \langle f_i,f\rangle=s_i,\qquad
   d_i=\|f_i-s_i f\|^2=t_i-s_i^2\ge0\quad(i\ge1).
~~~

The inner product follows from orthogonality of $U$ and $z^iU$. Since $t_{i-1}-t_i=A s_i^2$, we have the exact identity

~~~math
        t_i-\gamma^{2i}
            =a\sum_{l=1}^i\gamma^{2(i-l)}d_l.                         \tag{10}
~~~

Put $N=\lceil1/H\rceil$ and

~~~math
       \eta=\frac{a^2}H\sum_{i=0}^{4N}(t_i^2-\gamma^{4i}).
~~~

By the degree estimate, $4N<m/2-1$ eventually. All terms are nonnegative. We show $H-h_-\ll H\eta$. This is automatic for $\eta$ bounded away from zero.

Since $\gamma^{8N}\gg1$ and $a\asymp H$, summing (10) over $3N\le i\le4N$ gives

~~~math
     \sum_{l=1}^{3N}d_l\ll N\eta,\qquad
     0\le t_l-\gamma^{2l}\ll\eta\qquad(1\le l\le3N).
~~~

For each $1\le j\le N$ choose $1\le i\le N$ with $d_i+d_{i+j}\ll\eta$ by averaging. Then $|s_i|\gg1$. Deleting $j$ entries from $f_i-s_i f$ gives $f_{i+j}-s_i f_j$, whose norm is at most $\sqrt{d_i}$. Project orthogonally off $f$ to obtain

~~~math
                 |s_i|\sqrt{d_j}\le\sqrt{d_i}+\sqrt{d_{i+j}} .
~~~

Thus **every** $d_j$ through $N$ is $O(\eta)$, and $|s_j|=\gamma^j+O(\eta)$. Applying a single deletion to $f_j-s_j f$ gives $|s_{j+1}-s_j s_1|\le\sqrt{d_j}$. All these moduli through $N$ are bounded below by an absolute positive constant. Hence for sufficiently small $\eta$, writing $`\sigma=\mathop{\mathrm{sign}}s_1`$, the signs are $\sigma^j$ and

~~~math
                    s_j=(\sigma\gamma)^j+O(\eta)
                                \qquad(1\le j\le N).
~~~

Set $w=\sigma\gamma$ and $`g=(\sqrt A\,w^j)_{j\ge1}`$, a unit vector. The first $N$ entries of $f-g$ have norm $O(\eta)$. The tail of $g$ is $w^N g$, whereas $`\|f_N-w^N f\|\ll\sqrt\eta`$. Since $\gamma^N\le e^{-1}$, the triangle inequality gives $`\|f-g\|\ll\sqrt\eta`$. Consequently

~~~math
                U(w)=\gamma(1-\langle f,g\rangle)
                               =\tfrac12\gamma\|f-g\|^2\ll\eta .      \tag{11}
~~~

For each zero $\xi$ of $U$ put $v_\xi=|w-\xi|/|1-\bar\xi w|$. Then

~~~math
   \prod_\xi v_\xi=|U(w)|,\qquad
   \sum_\xi(1-v_\xi^2)
       \le\frac{1+\gamma}{1-\gamma}\sum_\xi(1-|\xi|^2)\ll1.
~~~

The product over $v_\xi\ge1/10$ is bounded below by an absolute positive constant by taking logarithms. For $v_\xi<1/10$ we have $|\xi-w|\le (1-\gamma^2)v_\xi/(1-\gamma v_\xi)$, which gives $|\xi|<\sqrt\gamma$ since $\gamma\ge1/2$. Thus the zero contributes more than $H/2$ and is unique if present. By (11) it is present for small $\eta$, it is real by conjugation, and $v_\xi\ll\eta$. Hence $|\xi-w|\ll H\eta$, proving $H-h_-\ll H\eta$.

Apply the same argument to the reciprocal. On the first $4N+1$ sites of each end, let $a_i^\pm$ and $q_i$ be indexed from that end. There $q_i\gg a$ and $q_i\le a_i^\pm\le a$. Thus $2q_i(p_i-q_i)\gg (a_i^\pm)^2-q_i^2$, writing $p_i$ in the same indexing. These cross terms pay for a constant fraction of both surpluses. The sum of the squares $(p_i-q_i)^2$ still contributes at least $(d-1)^2/m$ as after (8). The common error from completing both geometric series is exponentially small in $k$. This proves (9).

## A lower bound from the number of conjugates off the circle

Suppose $d\ge4$ and put $t=r_-+r_+-2$. Write $\omega=2$ if the monic reciprocal of $P$ differs from $P$, and $\omega=1$ otherwise. When $t>0$, for an absolute $C>1$,

~~~math
 \boxed{\displaystyle
        R\ge2\tanh H+(d-1)^2/m+c\frac{t}{d}(Cd)^{-d/t}-O(e^{-c_0 k}).}         \tag{12}
~~~

This gives a polynomial lower bound on the excess when a positive proportion of the conjugates are off the circle. An exponentially small estimate in the degree for every additional conjugate separately would lose that conclusion.

Put $L=(H-h_-)+(H-h_+)$. We can suppose $L<H/2$. Otherwise the [degree lower bound](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence) and $t\le d$ already give $L\gg(t/d)(Cd)^{-d/t}$. Thus there is a real root on each side carrying more than $H/2$ in absolute log modulus. Mark these two.

Take the monic least common multiple of $P$ and its monic reciprocal. It is squarefree of degree $N=\omega d$ and log measure $\omega H$. Its roots off the circle pair up by $z\mapsto1/\bar z$. Include reciprocal images among the marks. When $\omega=1$ the two marks already pair with one another by uniqueness. There remain $q=\omega t/2$ unmarked pairs, and the sum of the absolute log moduli on all the unmarked roots off the circle is $\omega L$.

In the Vandermonde matrix on all $N$ roots, subtract the row of the inner root from the row of the outer root in each unmarked pair. For a pair with log moduli $u,-u$, $u>0$, the $l$-th entry of the difference, starting at $l=0$, has modulus at most $2lu e^{lu}$. Ordinary rows have norm at most $\sqrt N\max(1,|z|^N)$. By Hadamard and then arithmetic-geometric means,

~~~math
  1\le|\det V|\le N^{N/2}e^{N\omega H}\prod_{\rm pairs}(2Nu)
           \le N^{N/2}e^{N\omega H}(2NL/t)^q .
~~~

The lower bound follows from the nonzero integer discriminant. Since $N/(2q)=d/t$, (9) proves (12).

If an unmarked root $\xi$ off the circle is real, the bound $L\gg2^{-d}$ also holds. Indeed some such root belongs to $P$ itself, and evaluating $P$ at the sign of that root gives $1\le2^{d-1}e^H\big||\xi|-1\big|$. If there are no real unmarked roots off the circle and $\omega=1$, extra roots occur in quartets, so $t\ge4$. For $\omega=2$ there are no roots on the circle since any such root would also be a root of the reciprocal. Then $t=d-2$. Consequently for $d\ge6$ and $t>0$, one always has $L\gg d^{-1}(Cd)^{-d/4}$, increasing $C$ if necessary. This bound still holds in degrees four and five by the same determinant argument and finiteness at bounded degree and measure.

## Distinguishing the Salem case with the same two counts

Fix $\lambda>0$. In this section restrict to $D\ge4$ and $m\ge D^{(1/4+\lambda)D}$. Choose a rational $0<\theta<1$ satisfying $\theta(1/4+\lambda)>1/4$. Put

~~~math
      Y=\left(\frac{m}{2^{2Dk}M_j^2}\right)^{1/m},\qquad
      T=\frac{2(Y-1)}{Y+1}.
~~~

Then at every sufficiently large eligible input satisfying $M_j\ge 2^{-m/2}$,

~~~math
   \boxed{\displaystyle
        R\le T+m^{-\theta}
             \quad\Longleftrightarrow\quad r_-=r_+=1.}              \tag{13}
~~~

Everything on the left is specified by $m,A_j,A_{j+1}$, where $A_l=m^{2l}M_l$. The comparison is algebraic and may be made exactly. The width requirement is large. It allows us to recognize even an additional conjugate very close to the circle.

Indeed $(\ln Y)/2$ is the upper estimate for $H$ in [equation (9) of the integer calculation](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#what-the-integer-removes). Thus $0\le T-2\tanh H\ll d\ln(m)/m$. If there is one root on either side, (3) implies the left side of (13).

Otherwise (9) and the last lower bound on $L$ give $R-2\tanh H\gg d^{-1}(Cd)^{-d/4}$, since the latter quantity dominates $m^{-\theta}$ and $e^{-c_0 k}$ along every sequence of these widths with $m\to\infty$. Also $d^2\ln^3(m)/m=o(m^{-\theta})$, justifying both comparisons.

When $r_-=r_+=1$ and $d\ge4$, there is a nonreal root on the unit circle. The irreducible polynomial is reciprocal since this root and its inverse are conjugate. The exterior root is real and its absolute value is a Salem number, allowing a change of sign. Conversely each fixed Salem number of log measure less than $(\ln2)/2$ appears at arbitrarily large inputs satisfying the restrictions, by the prime construction above. Therefore a uniform positive lower bound on $R$ just for the inputs **passing the numerical comparison in (13)** would prove the Salem gap. For the general gap the inputs failing (13) must also be treated.
