# The full sparse pressure from a fourth moment of the contracting modes

Let $\alpha$ run through nontorsion algebraic units with $H=\ln M(\alpha)\to0$, and let $d$ be the degree. All logarithms are natural. Write

~~~math
 Z_n(z)=\sum_{k=0}^n R_{n,k}z^k,\qquad
 R_{n,k}=\#\left\{w\in\{0,\pm1\}^n:
                 \sum_{j=0}^{n-1}w_j\alpha^j=0,\quad
                 |\mathrm{supp}\,w|=k\right\}.
~~~

Both signs count. This includes the zero word and makes no minimality assumption.

Let $V$ be the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of the sequences $(z^j)_{j\ge0}$ for conjugates $z$ inside the unit disk. Write $\Pi$ for orthogonal projection onto $V$. Define

~~~math
             a=\|\Pi e_0\|^2=1-e^{-2H},\qquad v=\Pi e_0/a .
~~~

Our only extra hypothesis is

~~~math
                  \boxed{\displaystyle H\sum_{j\ge1}v_j^4\to0.}       \tag{1}
~~~

It asks that no fixed positive fraction of the squared norm be on entries of order one. We do not know how to impose it on a general putative counterexample. For instance a single real contracting mode gives $v_j=z^j$ with $|z|=e^{-H}$ and the expression in (1) tends to $1/4$ in that model.

## Statement

On the character torus of the additive group $\mathbb Z[\alpha]$ write $y_j$ for the angle of a character at $\alpha^j$ and integrate with Haar probability. Define

~~~math
 F(\mathbf s)=\int\exp\left(\sum_j s_j\cos y_j\right),\qquad
 F_n(t)=F(t\,\mathbf1_{[0,n)}),\qquad
 P(t)=\lim_{n\to\infty} n^{-1}\ln F_n(t).
~~~

Here $\mathbf s$ has finite support. The width limit defining $P$ is at a fixed unit.

**Theorem.** Under (1), locally uniformly in $\lambda\ge0$,

~~~math
 \boxed{\displaystyle
      \frac{P(\lambda H)}H\longrightarrow(\lambda-1)_+,\qquad
      0\le \frac{\ln Z_n(\lambda H/2)}{nH}
                   \le(\lambda-1)_++o(1)\quad\text{for every }n.}    \tag{2}
~~~

The normalized logarithm of $Z_n$ also converges to $`(\lambda-1)_+`$ whenever $d\ln(2n)=o(nH)$. In particular the upper bound reaches $\lambda=1$ with a vanishing error even at short widths. The [one-site contour estimate](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md) reached $e^{-\gamma_{\rm E}}$ under the same hypothesis and gives an unconditional estimate at low activity.

The coefficient consequence at long widths is

~~~math
 \lim_{\delta\downarrow0}\ \lim_{H\to0}
       \frac1{nH}\ln\sum_{|k/(nH)-c|<\delta}R_{n,k}(H/2)^k
    =-I(c),\qquad
 I(c)=\begin{cases}
       0 & 0\le c\le1,
       \\ c\ln c-c+1 & c>1.
      \end{cases}                                                     \tag{3}
~~~

Here $c\ge0$ is fixed and $d\ln(2n)=o(nH)$. We prove existence of the inner limit below. One needs a separate argument on the flat part, where exponential tilting at a differentiability point cannot select the requested weight.

## A uniform fourth moment for weighted projections

Put $u_j=\Pi e_j$, viewed as vectors in $V$. Then $`\sum_{j\ge0}u_j u_j^*=I_V`$. By invariance of $V$ under the left shift and the norm of evaluation at zero, $`\|u_j\|^2\le a`$ for all $j$. We claim that for any fixed $b>0$, uniformly over nondecreasing real sequences $b\le m_j\le1$ and indices $i\ge0$,

~~~math
 K=\sum_{j\ge0}m_j u_j u_j^*
       \quad\Longrightarrow\quad
     \sum_{j\ge0}|\langle u_j,K^{-1}u_i\rangle|^4=o(H^3).             \tag{4}
~~~

In particular (1) is used only on one column, before introducing weights.

Identify the complexified sequence space with the Hardy space on the circle, with normalized measure. Let $B$ be the finite Blaschke product with zeros at the contracting conjugates, normalized by $b_0=B(0)=e^{-H}$. The constant term follows by multiplying the moduli of those conjugates, since $\alpha$ is a unit. Orthogonality to the conjugate modes is vanishing at the corresponding points. Division by each Blaschke factor preserves the boundary norm after cancellation of its zero. Thus

~~~math
       \Pi f=f-BP_+(\overline B f),\qquad
       \Pi 1=1-b_0 B,\qquad \|\Pi 1\|^2=1-b_0^2,
~~~

where $P_+$ keeps nonnegative frequencies. For $D=B-b_0$ we have

~~~math
 \|D\|_\infty\le2,\quad \|D\|_2^2=a,\quad
 \|D\|_4=O(H^{1/4}),\quad
 \sum_{k\in\mathbb Z}|\widehat D(k)|^4=o(H^3).
~~~

The last estimate is exactly (1) after rescaling. Since $|D|^2=a-2b_0\Re D$, Parseval for circle convolution gives

~~~math
               \||D|^2*|D|^2\|_2=o(H^{3/2}).                         \tag{5}
~~~

Consider families of circle functions $f$ satisfying uniformly

~~~math
     \|f\|_2=O(\sqrt H),\qquad \|f\|_4=O(H^{1/4}),\qquad
            \sum_k|\widehat f(k)|^4=o(H^3).                           \tag{6}
~~~

These bounds persist under linear combinations with a bounded sum of absolute coefficients, multiplication by monomials, and Fourier truncation to a half-line. For the last assertion only the $L^4$ norm needs explanation. If $g=P_{\le i} f$ for a trigonometric polynomial, then $P_{\le0}|g|^2=P_{\le0}(f\bar g)$ by frequency support. By symmetry of the frequencies of $|g|^2$,

~~~math
         \|g\|_4^2\le\sqrt2\,\|P_{\le0}|g|^2\|_2
                         \le\sqrt2\,\|f\|_4\|g\|_4 .
~~~

Use reflection and density for the general statement. A monotone multiplier $m_j$ on nonnegative frequencies is a sum of tail cutoffs with nonnegative coefficients of total at most one, so it also preserves (6).

Multiplication by $B$ or $\bar B$ preserves (6) too. For the last bound use Cauchy–Schwarz in the convolution integral to get

~~~math
     |(Df)*(Df)|^2\le (|D|^2*|D|^2)(|f|^2*|f|^2).
~~~

By the triangle inequality for the integral of translates,
$`\||f|^2*|f|^2\|_2\le\|f\|_2^2\|f\|_4^2=O(H^{3/2})`$.
Integrate the display and use (5) and Parseval. This gives $\sum_k|\widehat{Df}(k)|^4=o(H^3)$, with the identical estimate for $\bar D f$. Adding back the constant part proves the assertion.

Writing $e_i$ for the monomial of degree $i$, we have

~~~math
          u_i=a e_i-b_0 D e_i-BP_+(\bar D e_i).
~~~

Each term satisfies (6), uniformly in $i$. On $V$, $K$ acts by the diagonal coefficient multiplier followed by $\Pi$, so every fixed polynomial in $K$ applied to $u_i$ still satisfies (6). Since $bI\le K\le I$, approximate $K^{-1}$ in operator norm to accuracy $\eta$ by a polynomial depending only on $b,\eta$, using the geometric series in $I-K$. The remainder on $u_i$ has norm at most $\eta\sqrt a$ and each coordinate has magnitude at most $\eta a$ by evaluation on $V$. Its sum of fourth powers is at most $\eta^4 a^3$. Taking first $H\to0$ and then $\eta\downarrow0$ proves (4).

## Couplings chosen by a variational problem

Fix $0<\lambda<1$ and $t=\lambda H$. Suppose along a subsequence that $P(t)/t\ge 2b$ for some fixed $b>0$. Choose $\epsilon>0$ such that $\lambda(1+\epsilon)<1$. We will derive a contradiction.

We use the [two-copy monotonicity proof and boundary estimate](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations). For nonnegative couplings the means
$m_j(\mathbf s)=\partial_{s_j}\ln F(\mathbf s)$ are in $[0,1]$ and increase with every coupling. With sites $1,\ldots,n$ at coupling $t$ and all others zero, the limiting mean at site zero is at least $P(t)/t-t/2$.

For each finite interval $J$ maximize

~~~math
       L_J(\mathbf s)=\ln F(\mathbf s)
                    -\frac1{2\epsilon t}\sum_{j\in J}(s_j-t)^2
~~~

over $s_j\ge0$ on $J$, setting the others to zero. The quadratic term dominates linear growth. The derivative at any zero coordinate of $J$ is positive, so every maximizer satisfies

~~~math
                  s_j=t(1+\epsilon m_j(\mathbf s)),\qquad j\in J.
~~~

There is a greatest maximizer in the coordinatewise order. Indeed, monotonicity of the means gives supermodularity of $\ln F$ by integrating the derivatives in the coordinates raised by the coordinatewise maximum. The penalty is additive over coordinates. Thus for $I\subseteq J$ and profiles supported on $I,J$ respectively,

~~~math
        L_I(\mathbf r\wedge\mathbf s)+L_J(\mathbf r\vee\mathbf s)
                  \ge L_I(\mathbf r)+L_J(\mathbf s).
~~~

Here $\wedge,\vee$ denote coordinatewise minimum and maximum. For equal intervals this shows closure of maximizers under maximum, and compactness gives the greatest one by maximizing each coordinate and taking the maximum of these profiles. For nested intervals it shows the greatest maximizers increase under inclusion.

Take the increasing limit of greatest maximizers on $[0,n)$ and the corresponding means, writing $s_j,m_j$ for their limits at $j\ge0$. Translation preserves the optimization problem since multiplication by the unit is an automorphism. Comparing $[1,n+1)$ with $[0,n+1)$ shows that $s_j$ and hence $m_j$ are nondecreasing in $j$. The boundary estimate at site zero and $s_j\ge t$ on each finite interval imply, for small enough $H$,

~~~math
               b\le m_0\le m_j\le1,\qquad s_j=t(1+\epsilon m_j).
~~~

For a finite maximizer and any nonnegative increment $\boldsymbol\delta$ on its interval, maximality gives

~~~math
 \ln F(\mathbf s+\boldsymbol\delta)-\ln F(\mathbf s)
          \le\sum_j m_j(\mathbf s)\delta_j
                  +\frac1{2\epsilon t}\sum_j\delta_j^2.                \tag{7}
~~~

This is why the quadratic perturbation is useful. The linear cost uses the actual site means and the error starts at the fourth power of a contour shift.

## The determinant pays for the boundary

For $w\in V$, shift $y_j$ to $y_j+iw_j$ in the numerator of the mean of $e^{iy_i}$. Its unshifted mean equals the cosine mean by reflection. Every such $w$ comes from a real additive functional given by embeddings. The shift is therefore a translation of the integration path in an entire periodic integral, as in the [contour argument](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#moving-the-endpoint-integral). Take absolute values and apply (7) with $\delta_j=s_j(\cosh w_j-1)$. At fixed unit and fixed $i,w$, pass to the half-line limit. Bounded couplings and $w\in\ell^2$ give summable domination. This yields

~~~math
     \ln m_i\le -w_i+
             \sum_{j\ge0}\left(m_j\delta_j+
                        \frac{\delta_j^2}{2\epsilon t}\right).
~~~

Use $K$ from (4) for the limiting means. Set $T=t(1+\epsilon)$ and choose $w=K^{-1}u_i/T$ as an element of $V$. Then

~~~math
      w_j=\frac{\langle u_j,K^{-1}u_i\rangle}{T},\qquad
      |w_j|\le\frac a{bT}=O(1),\qquad
      t\sum_j w_j^4=o(1)
~~~

uniformly in $i$, by (4). Taylor's formula on that bounded interval and $s_j\le T$ give

~~~math
   \ln m_i
          \le -w_i+\frac T2\sum_j m_j w_j^2+o(1)
          =-\frac{\langle u_i,K^{-1}u_i\rangle}{2T}+o(1).            \tag{8}
~~~

All constants here may depend on $b,\epsilon,\lambda$.

Let $A$ be the adjoint on $V$ of the left shift restricted to $V$. Then $u_{i+1}=Au_i$ by evaluation. The shift on the complexified space has the distinct contracting conjugates as eigenvalues, by the geometric sequences defining $V$. Hence $|\det A|=e^{-H}$. Write $\Delta_i=m_i-m_{i-1}$ with $m_{-1}=0$. We have

~~~math
             K-AKA^*=\sum_{i\ge0}\Delta_i u_i u_i^*\ge0 .
~~~

Consequently the eigenvalues $\mu_j$ of $`K^{-1/2}AKA^*K^{-1/2}`$ lie in $(0,1]$ and have product $e^{-2H}$. Taking the trace after conjugating the difference by $K^{-1/2}$ gives

~~~math
 \begin{aligned}
  1-e^{-2H}
    &\le \sum_j(1-\mu_j)
       =\sum_i\Delta_i\langle u_i,K^{-1}u_i\rangle
    \\ &\le 2T\left(\sum_i\Delta_i(-\ln m_i)+o(1)\right)
    \\ &\le 2T\left(\int_0^1-\ln x\,dx+o(1)\right)=2T(1+o(1)).
 \end{aligned}
~~~

The uniform error in (8) is summed against total mass at most one. The logarithmic sum uses right endpoints for a decreasing integrand. Dividing by $2H$ contradicts $\lambda(1+\epsilon)<1$. This proves $P(\lambda H)=o(H)$ for every fixed $\lambda<1$ with $\lambda\ge0$.

## Pressure and coefficients

The [boundary argument](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations) gives $0\le\ln Z_n(t/2)\le\ln F_n(t)\le nP(t)$ for $0\le t\le1$, with $P$ increasing and 1-Lipschitz. Thus the bound just proved extends to $\lambda=1$ by continuity uniformly in the units, and the increase above it is at most $(\lambda-1)H$.

For the reverse inequality, binary sums occupy at most $(6n)^d e^{nH}$ values. Indeed in each real coordinate, and in each of the two real coordinates of a complex embedding, use intervals of length $1/2$ to partition the range bounded in absolute value by $n\max(1,|z|)^n$ for that conjugate $z$. Distinct sums in the same box would give a nonzero algebraic integer with absolute norm below one. The collision probability of two independent binary sums with bit bias $q$, where $q(1-q)=t/(2+2t)$, is $Z_n(t/2)/(1+t)^n$. Consequently

~~~math
          \ln Z_n(t/2)\ge n\ln(1+t)-nH-d\ln(6n).
~~~

This proves (2), taking the width limit first for $P$. Uniformity on bounded $\lambda$ intervals follows from the common Lipschitz bound for the scaled $P$ and the explicit lower bound for $Z_n$.

At every width an individual coefficient satisfies, for each fixed $\lambda>0$,

~~~math
    R_{n,k}(H/2)^k
             \le \exp\big(nH((\lambda-1)_++o(1))-k\ln\lambda\big).
                                                                         \tag{9}
~~~

Taking $\lambda=1$ covers all weights simultaneously. For $k/(nH)\to c>1$ take $\lambda=c$ to save $I(c)nH$ in the exponent up to $o(nH)$.

Now assume $d\ln(2n)=o(nH)$ and write $N=nH\to\infty$. For fixed $\lambda>1$ tilt the weights to the probability law proportional to $R_{n,k}(\lambda H/2)^k$. For each sufficiently small real $h$ the scaled log moment generating function of $k$ converges to

~~~math
      \lim\frac1N\ln\frac{Z_n(\lambda e^h H/2)}{Z_n(\lambda H/2)}
                       =\lambda(e^h-1).
~~~

By the exponential Markov inequality with a small positive and a small negative $h$, the probability of $|k/N-\lambda|\ge\rho$ is exponentially small in $N$ for every fixed $\rho>0$. Undoing the tilt on the complementary interval gives

~~~math
 \liminf\frac1N\ln\sum_{|k/N-\lambda|<\rho}R_{n,k}(H/2)^k
                         \ge -I(\lambda)-\rho\ln\lambda .             \tag{10}
~~~

For any open weight interval containing $c>1$ take $\lambda=c$ and let $\rho\downarrow0$ inside the interval. For an interval containing $0<c\le1$, take any $\lambda>1$ and work at prefix length $n'=\lfloor cn/\lambda\rfloor$. The width assumption persists. A return on the prefix pads injectively by zeros, and the center $\lambda n'H/N$ tends to $c$. Thus (10) on the prefix, with $\rho\downarrow0$, gives a lower exponent at least $-(c/\lambda)I(\lambda)$ on the original scale. Send $\lambda\downarrow1$. For an interval containing zero use the empty word.

For the matching upper exponent on $|k/N-c|<\delta$, use the entire sum at $\lambda=\max(1,c-\delta)$ and pull out the bound $\lambda^{-(c-\delta)N}$ when undoing the tilt. This gives $-I(\max(0,c-\delta))$, exactly the supremum of the lower exponents over the interval by continuity. This proves (3).

## Transfer to a prime cycle and the remaining gap

Suppose the minimal polynomial vanishes at $x$ modulo a prime $p$ and $p>n^d e^{nH}$. Then every signed return among the first $n$ powers of $x$ lifts to a return at $\alpha$. Indeed its value at $\alpha$ has absolute norm at most $n^d e^{nH}$ and its norm is divisible by $p$ by reduction at $x$. The converse follows by the same reduction. Thus all the coefficients above are unchanged. For $n=\lceil\log_2p\rceil$ the size condition is automatic along the long widths in (3), and $x$ has order at least $n$ by applying the same argument to a difference of two powers.

The upper bound at $\lambda=1$ allows $(2/H)^k\exp(o(nH))$ returns. At weights comparable to $nH$ the interval estimate shows why a fixed exponential improvement for **all** returns below the transition cannot work. The [lower bound for primitive returns](primitive-returns-beyond-an-exponential-weight-cutoff.md) asks about returns having no proper vanishing subsum, with an additional gap constraint and a potentially much smaller weight. Extracting a strict saving for that class remains open.
