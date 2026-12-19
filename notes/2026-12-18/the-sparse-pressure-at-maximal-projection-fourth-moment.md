# The sparse pressure at maximal projection fourth moment

Let $\alpha$ be a nontorsion algebraic unit and put $H=\ln M(\alpha)$. Let $V$ be the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of $(z^j)_{j\ge0}$ for conjugates $z$ inside the unit disk. Write $\Pi$ for the orthogonal projection onto $V$ and put

~~~math
       a=\|\Pi e_0\|^2=1-e^{-2H},\qquad
       v=\Pi e_0/a,\qquad
       \mathcal R=H\sum_{j\ge1}v_j^4 .
~~~

On the character torus of the additive group $\mathbb Z[\alpha]$, let $y_j$ be the angle in radians at $\alpha^j$. With Haar probability and any finite set of sites $I$, write

~~~math
       F_I(t)=\int\exp\left(t\sum_{j\in I}\cos y_j\right),\qquad
       P(t)=\lim_{n\to\infty}\frac{\ln F_{[0,n)}(t)}n
                 \qquad(t\ge0).
~~~

The width limit is at a fixed unit. For a signed word $`w\in\{0,\pm1\}^n`$ write $|w|_0$ for its number of nonzero entries and set

~~~math
       Z_n(z)=\sum_{w:\,\sum_{j\lt n} w_j\alpha^j=0} z^{|w|_0}.
~~~

**Theorem.** At every unit as above,

~~~math
              \boxed{\displaystyle
                 \mathcal R\le\frac{H}{e^{4H}-1}.}                    \tag{1}
~~~

Along any sequence with $H\to0$ and $\mathcal R\to1/4$, locally uniformly for $\lambda\ge0$,

~~~math
       \frac{P(\lambda H)}H\longrightarrow(\lambda-1)_+,
       \qquad
       0\le\frac{\ln Z_n(\lambda H/2)}{nH}
                 \le(\lambda-1)_++o(1)\quad\text{at every width}.    \tag{2}
~~~

The hypothesis allows the number of contracting roots to grow and does not require an individual root to carry a fixed fraction of $H$. With one real contracting root of modulus $e^{-H}$, one has $|v_j|=e^{-jH}$ and equality in (1). The [weighted projection proof](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md) gives (2) at the other extreme $\mathcal R\to0$.

The proof here projects a signed return onto the single sequence $v$. It first records all digits at sites with $|v_j|\ge\eta$. The remaining sites have small total squared weight. One marked nonzero digit in the recorded set must therefore fit in a short interval after the other recorded digits are fixed. Near equality in (1) gives the precise distribution needed to count those possible sites.

## The distribution forced by near equality

Let $B(z)=\sum_{i\ge0}b_i z^i$ be the finite Blaschke product of the contracting conjugates, with $b_0=e^{-H}$. By the [Hardy space projection formula](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections), the orthogonal complement of the complexified space is $BH^2$. The translates $z^j B$ for $j\ge0$ are an orthonormal basis of this complement. In particular

~~~math
       a_i=\|\Pi e_i\|^2=1-\sum_{k=0}^i|b_k|^2,\qquad
       v_i=-b_0 b_i/a\quad(i\ge1).
~~~

The coefficients are real by conjugation invariance. Thus $x_i=a_i/a$ decreases from one to zero. With $c=e^{2H}-1$ we have for $i\ge1$

~~~math
              x_{i-1}-x_i=c v_i^2,\qquad 0\le v_i^2\le x_i.          \tag{3}
~~~

The inequality is Cauchy–Schwarz applied to $\Pi e_0,\Pi e_i$. Summing the differences of the squares of the $x_i$ gives

~~~math
      1=2c\sum_{i\ge1}v_i^2(x_i-v_i^2)
                       +(2c+c^2)\sum_{i\ge1}v_i^4 .
~~~

Since $2c+c^2=e^{4H}-1$, this proves (1).

Suppose now $\mathcal R\to1/4$. Then $c\sum_i v_i^2(x_i-v_i^2)\to0$, where here and below sums over projection entries omit $i=0$. The probability measure placing weight $cv_i^2$ at $x_i$ tends weakly to uniform measure on $[0,1]$, by (3) and the mesh bound $c\to0$. Moving each atom from $x_i$ to $v_i^2$ has mean displacement tending to zero, so the same weak limit holds there. As $H/c\to1/2$,

~~~math
        H\sum_{i\ge1}v_i^2\,\delta_{v_i^2}
                      \ \longrightarrow\ \tfrac12\,dx
                                \quad\text{on }[0,1].                \tag{4}
~~~

In particular, with $`J_\eta=\{i\ge1:|v_i|\ge\eta\}`$ and fixed $0\lt\eta\lt1$,

~~~math
 \begin{aligned}
       H|J_\eta|&\longrightarrow\ln(1/\eta),
       & H\sum_{i\notin J_\eta,\ i\ge1}v_i^2
                       &\longrightarrow\eta^2/2,
       \\ H\sum_{i\in J_\eta}\delta_{|v_i|}
                       &\longrightarrow \frac{ds}{s}
                                  \quad\text{on }[\eta,1].
 \end{aligned}                                                       \tag{5}
~~~

For the last measure divide by $x$ on $[\eta^2,1]$ in (4) and substitute $s=\sqrt x$. The limiting measure has no atoms, so these counts converge uniformly over subintervals of $[\eta,1]$, by partitioning into finitely many intervals of arbitrarily small limiting mass.

## A criterion using one real projection

We prove a more general estimate along a sequence with $H\to0$. It suffices that $v$ be given by a real additive functional on $\mathbb Z[\alpha]$ evaluated at the powers, that $v_0=1$, $|v_j|\le1$ and that $v$ be square summable for each unit. The projection above has these properties because elements of $V$ are combinations of the real and imaginary parts of embeddings.

Suppose that for some $\kappa>0$ the following hold.

* For every fixed $0\lt\delta\lt1$, the measures $H\sum_{i\in J_\delta}\delta_{|v_i|}$ converge weakly on $[\delta,1]$ to a measure with bounded density there. The density bound may depend on $\delta$.
* For all sufficiently small $\eta>0$,
  $\limsup_{H\to0} H\sum_{i\notin J_\eta,\ i\ge1}v_i^2\le C\eta^2$ with one fixed $C$.
* The sizes satisfy

~~~math
           \limsup_{\eta\downarrow0}
           \frac{\limsup_{H\to0}H|J_\eta|}{\ln(1/\eta)}
                    \le\kappa .
~~~

Then for every $\lambda\ge0$,

~~~math
              \boxed{\displaystyle
                 \limsup_{H\to0}\frac{P(\lambda H)}H
                             \le (\lambda-1/\kappa)_+.}               \tag{6}
~~~

For (2), use (5) to take $\kappa=1$.

## The coefficient estimate after recording sites

For $t>0$ let $A_n(t)$ be the mean of $\cos y_0$ with sites $1,\ldots,n$ at coupling $t$. We use the [monotonicity and boundary estimates](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations). In particular all cosine means increase with every nonnegative coupling. We have

~~~math
          A_n(t)\uparrow A(t),\qquad
          A(t)\le P(t)/t\le A(t)+t/2,\qquad
          \ln F_{[0,n)}(t)\le nP(t).
~~~

Write $`I_n=\{1,\ldots,n\}`$. For a finite $J\subset\mathbb N_{\ge1}$, let $L=I_n\setminus J$ once $n\ge\max J$, using $n\ge1$ for empty $J$. At fixed $\alpha,t,J$ we claim

~~~math
             \limsup_{n\to\infty}\frac{F_L(t)}{F_{I_n}(t)}
                             \le e^{-P(t)|J|}.                        \tag{7}
~~~

Indeed insert the missing sites in decreasing order. When adding $i$ all sites strictly to its right through $n$ are already present. Integrate the cosine mean at $i$ as its coupling increases from zero to $t$. By monotonicity, dropping all sites on the left only decreases the resulting log gain. The gain for that future alone is $\ln F_{[0,n-i+1)}(t)-\ln F_{[0,n-i)}(t)$ by translation, which tends to $P(t)$ by monotonicity of the increments. Sum over the fixed finite set $J$.

For $y\in\mathbb Z[\alpha]$ let $Q_L(y)$ denote the Fourier coefficient at $y$ of the exponential defining $F_L(t)$. Write $\ell(y)$ for the real additive functional giving the $v_j$. For any $r\ge0$,

~~~math
     0\le\frac{Q_L(y)}{F_L(t)}
       \le\exp\left(-r|\ell(y)|+
                  t\sum_{j\in L}(\cosh(rv_j)-1)\right).              \tag{8}
~~~

Nonnegativity follows from the exponential series. For the upper bound shift the integration path by the imaginary translate of the functional, choosing the sign that contributes $e^{-r|\ell(y)|}$ from the Fourier character. This is the [periodic contour shift](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#moving-the-endpoint-integral). Taking absolute values raises each coupling to $t\cosh(rv_j)$. The log integral increases by at most the sum of the coupling increments. In particular the ratio is at most one by taking $r=0$.

Let $D_k(t)$ be the coefficient of $e^{iky}$ in $e^{t\cos y}$. Expanding the exponential of $(t/2)(e^{iy}+e^{-iy})$ gives nonnegative symmetric coefficients with

~~~math
       \sum_k D_k(t)=e^t,\qquad
       1\le D_0(t)=1+O(t^2),\qquad
       \sum_{k\ne0} D_k(t)=O(t)\quad(0\lt t\le1).
~~~

By reflection the endpoint mean is also the mean of $e^{iy_0}$. Expand just the sites in $J$. Symmetry of the Fourier coefficients gives

~~~math
       A_n(t)=\frac{F_L(t)}{F_{I_n}(t)}
         \sum_{k\in\mathbb Z^J}
           \left(\prod_{j\in J} D_{k_j}(t)\right)
             \frac{Q_L(1+\sum_{j\in J}k_j\alpha^j)}{F_L(t)} .         \tag{9}
~~~

The scalar argument in (8) is now $1+\sum_{j\in J}k_j v_j$.

## Counting the possible positions of one marked digit

Fix $\lambda>0$ and $t=\lambda H$. Pass to a subsequence on which $P(t)/H\to p$. Then $0\le p\le\lambda$, and $A(t)\to p/\lambda$. We will show that $p>0$ implies $\kappa(\lambda-p)\ge1$.

Take $0\lt\eta\lt\delta\lt1$ sufficiently small, with $\delta$ fixed first. We estimate (9) for $J=J_\eta$ in three parts. For any fixed small scale $s$ equal to $\delta$ or $\eta$, in the complementary sites to $J_s$ the cost in (8) at $r=1/s$ satisfies

~~~math
         t\sum_{j\in I_n\setminus J_s}(\cosh(v_j/s)-1)
          \le (\cosh 1-1)\frac{\lambda H}{s^2}
                       \sum_{j\ge1,\ j\notin J_s}v_j^2
          \le C_\lambda                                               \tag{10}
~~~

for sufficiently small $H$ depending on $s$, with $C_\lambda$ independent of $s,n$.

First consider terms with $k_j=0$ for every $j\in J_\delta$. Sum out all other recorded digits, so this part is exactly

~~~math
        D_0(t)^{|J_\delta|}
            \frac{Q_{I_n\setminus J_\delta}(1)}{F_{I_n}(t)} .
~~~

Dropping sites cannot increase the normalizing integral by monotonicity. Equations (8) and (10) bound this contribution by $D_0(t)^{|J_\delta|}\exp(-1/\delta+C_\lambda)$. The prefactor tends to one as $H\to0$ at fixed $\delta$, since $H|J_\delta|$ is bounded.

Next put $b=\eta\ln^2(1/\eta)$. For any terms with

~~~math
                    \left|1+\sum_{j\in J} k_j v_j\right|>b,
~~~

take $r=1/\eta$ in (8). Their total contribution is at most

~~~math
        \frac{F_L(t)}{F_{I_n}(t)}\,e^{t|J|}
                   \exp\big(-\ln^2(1/\eta)+C_\lambda\big).            \tag{11}
~~~

Finally, in the remaining terms the displayed absolute value is at most $b$ and at least one $i\in J_\delta$ has $k_i\ne0$. Mark such an $i$, paying for all choices. Replace its digit by zero to form a vector $k'$ on $J$. For a fixed $k'$ and a proposed nonzero marked digit $c$, the constraint is

~~~math
            \left|1+\sum_{j\in J} k'_j v_j+c v_i\right|\le b .
~~~

Consequently $|v_i|$ must lie in a subinterval of $[\delta,1]$ of length at most $2b/|c|\le2b$, by taking the absolute value of the allowed interval for $v_i$. The bound is uniform in the location of the interval. By the weak convergence and bounded density hypothesis the number of possible $i$ is at most $(C_\delta b+o(1))/H$ as $H\to0$ for fixed $\delta,\eta$. Uniformity over intervals follows by the same finite partition argument as for (5).

The original product of weights is the weight of $k'$ times $D_c(t)/D_0(t)$. We can discard the restriction $k'_i=0$ in the upper bound on the count. Sum the weights of all $k'$ to get $e^{t|J|}$, sum the nonzero digit costs to get $O(t)$, and use $Q_L/F_L\le1$. Thus these terms contribute at most

~~~math
        \frac{F_L(t)}{F_{I_n}(t)}\,e^{t|J|}
                         \big(C_{\lambda,\delta} b+o(1)\big).         \tag{12}
~~~

Take $n\to\infty$ first at each fixed unit. Equations (7), (11) and (12) use the same factor, bounded in the limit by $\exp((t-P(t))|J_\eta|)$. If $\kappa(\lambda-p)\lt1$, choose $\gamma$ strictly between this quantity and one. For all sufficiently small fixed $\eta$, the upper limit of the factor as $H\to0$ is at most $\eta^{-\gamma}$ by the size hypothesis. We conclude

~~~math
   \frac p\lambda\le e^{-1/\delta+C_\lambda}
       +\eta^{-\gamma}
          \left(e^{-\ln^2(1/\eta)+C_\lambda}
                      +C_{\lambda,\delta}\eta\ln^2(1/\eta)\right).
~~~

Let $\eta\downarrow0$ and then $\delta\downarrow0$. This forces $p=0$ and proves (6).

## Return to signed words

Under near equality in (1), formula (6) gives the required upper bound for $P$. For $0\le t\le1$, Fourier inversion and $1+t\cos y\le e^{t\cos y}$ give $Z_n(t/2)\le F_{[0,n)}(t)$. The [binary collision lower bound](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients) gives $P(t)\ge\ln(1+t)-H$ by taking the width limit at each fixed unit. The empty word supplies the lower bound zero for the log of $Z_n$. Together these prove (2), locally uniformly in $\lambda$ by the common Lipschitz bound one for $P(\lambda H)/H$.

In particular, along a sequence where $P(H)/H$ is bounded below by a positive constant, $\mathcal R$ must stay away from both zero and $1/4$. The [estimate from products of conjugates](the-fourth-moment-from-products-of-conjugates.md) also forces concentration of a positive part of the contracting log mass on a vanishing fraction of the conjugates. The pressure bound in this intermediate case remains open.
