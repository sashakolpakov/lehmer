# A covering bound from mixed coordinate and Euclidean tests

We adapt the covering argument in [Letwin, Reis and Rothvoss, *Integer programming in single-exponential time*, Sections 6–7 and Appendix B](https://hexagonmath.org/pdf/2612.01564v1#page=20), abbreviated LRR below. A coordinate direction can be charged its one-dimensional total variation. This lets us use a nearly uniform density on a cube, while retaining the Euclidean derivative estimate on a second set of directions. Both parts contribute volume in the **same** lattice quotient.

## The covering criterion

Let $\Lambda$ be a full lattice in $\mathbb R^n$, $D=[-1,1]^n$ and $B_2^n$ the Euclidean unit ball. Let $g$ be a nonnegative Lipschitz function on the line, supported on $[-1,1]$, positive on the interior and normalized by $\int g^2=1$. Set

~~~math
               a=\int_{\mathbb R}|(g^2)'|,\qquad
               G=2\left(\int_{\mathbb R}|g'|^2\right)^{1/2}.
~~~

**Theorem.** Fix $T>0$. For every $1\le d\le n$ and every real linear map $Q:\mathbb R^n\to\mathbb R^d$ satisfying $Q\Lambda=\mathbb Z^d$, suppose one can choose

* an integer $0\le r\le d$ and a set $J$ of $d-r$ distinct coordinate indices,
* a rank-$`r`$ orthogonal projection $P$ in $\mathbb R^n$,
* positive real numbers $b,c$,

such that

~~~math
 \begin{gathered}
        B=b\sum_{j\in J}[-e_j,e_j]+c\sqrt r\,P B_2^n,\qquad
        H=a b(d-r)+G c r ,

       \\ \boxed{\displaystyle
        \mathop{\mathrm{vol}}_d(QB)^{1/d}\ge
                    \frac{\mathrm e H}{T d}.}                          \tag{1}
 \end{gathered}
~~~

Then

~~~math
                       \Lambda+T D=\mathbb R^n .                       \tag{2}
~~~

Volume in the target is ordinary Lebesgue volume, so the image lattice has covolume one. A summand with no directions is zero. There is no orthogonality requirement between the two sets of directions. One can replace $a,G$ in (1) by upper bounds.

For instance take $g$ constant on $[-19/20,19/20]$ and linear down to zero on the two remaining intervals. Its squared plateau height is $15/29$, so $a=30/29$ and $G=2\sqrt{600/29}\lt10$. Taking $b=1/a$ and $c=1/G$ makes $H=d$. In particular a pure coordinate test with a unit minor works at $T=\mathrm e a/2\lt 3/2$. The last threshold is useful for an integer lattice, since any integer point strictly within sup distance $3/2$ of $(1/2,\ldots,1/2)$ has binary coordinates.

## The part of the covering proof used here

We give the details of the changes to LRR. We use their vanishing criterion and minimization in [Section 6](https://hexagonmath.org/pdf/2612.01564v1#page=20), the balance and compactness in [Sections 7.1–7.2](https://hexagonmath.org/pdf/2612.01564v1#page=23), and the Taylor exponent construction in [Sections 7.4–7.6](https://hexagonmath.org/pdf/2612.01564v1#page=25). The two estimates we change are the upper bound for the amount of rank lost on shrinking the level sets, and the volume used to restore independent characters in the quotient.

Use the single body $D$ and the function

~~~math
                      f(x)=\prod_{j=1}^n g(x_j).
~~~

The LRR argument takes $T>2$ for its own contradiction at the end. Equivalently one may use any auxiliary $T'>2$ there, with body $D'=(T/T')D$, the correspondingly rescaled, normalized function and scale $m'=mT'/T$. The frequencies in $m'D'=mD$, the ratios $T'/m'=T/m$, the normalized sample masses and the conclusion $T'D'=TD$ are unchanged. The energy normalization of LRR Theorem 4.1 is used in Section 7.3, where we will supply a different bound. The lattice determinant hypothesis there enters only in the quotient count in Appendix B, which we also replace.

Here are the precise minimization facts we use. For a test $v$ in LRR Section 6.1 write $A(v)$ for its cost. It assigns orders to Laurent polynomials in the characters with frequencies in $\Lambda$. Its dimension is the rank on the free face as defined there. For a finite $E\subset\Lambda$ put

~~~math
  R_v(E)=\min_{\mathcal B}
       \sum_{F\in\mathcal B}\exp(-T v(F)/m),
   \qquad
  Z_v(w)=\int_0^\infty R_v(\{u:w_u\ge s\})\,ds ,
~~~

where the minimum is over bases of the character span for $E$. The rank is translation invariant, monotone and submodular by LRR Section 6.3. For a nonnegative array $w$ of finite support, a greedy marginal vector lists the increments of $R_v$ in nonincreasing order of the positive $w_u$, with arbitrary ties, and is zero off the support. Every convex combination $l$ of these vectors satisfies

~~~math
    Z_v(w)=\sum_u l_u w_u,\qquad Z_v(w')\ge\sum_u l_u w'_u              \tag{3}
~~~

for every nonnegative finitely supported $w'$ by LRR Lemma 6.3.

For $m$ tending to infinity take $R=\sum_{u\in\Lambda}f(u/m)^2$ and $\sigma_u=f(u/m)^2/R$. At each scale minimize

~~~math
           A(v)+\log Z_v(w)-\sum_{\sigma_u>0}\sigma_u\log w_u
~~~

over tests and arrays positive precisely on the support of $\sigma$. This is LRR (6.2) for one body. Minimum attainment and bounded cost follow from their Section 6.5. If all minimizing tests at one such scale have dimension zero, the argument immediately following their Proposition 6.4 gives (2). Indeed take bases realizing the ranks at the minimizing array's positive levels. Their weighted exponential sums overestimate the corresponding ranks at other tests and agree at the minimum. This gives exactly the hypothesis of LRR Lemma 6.1.

Assume (2) fails. Passing to a sequence, we have minimizing tests of one fixed dimension $d\ge1$. In what follows $v,w$ and the arrays depend on the scale. Normalize $Z_v(w)=R$. The balance and translation estimates of LRR (7.1)–(7.4) give convex combinations $l$ of greedy marginals such that, on the grid $\Lambda/m$,

~~~math
         l_u w_u=f(u/m)^2,\qquad c_0\le l_u\le1
                      \quad(w_u>0)
~~~

with $c_0>0$ independent of $m$. Extend $\sqrt w$ from the grid with a common Lipschitz bound as in LRR Section 7.2. Along a subsequence these extensions converge uniformly to a compactly supported Lipschitz function $h$ with $f\le h\le c_0^{-1/2}f$. Put $p=f/h$ in the interior of $D$ and zero outside, and let $W=h^2$. The arrays $\sqrt l$, extended on fundamental cells of diameter $O(1/m)$, converge almost everywhere to $p$. We use the quadratic derivative estimate LRR (7.4),

~~~math
         \int p^2|\partial_e h|^2\le\int|\partial_e f|^2
                        \qquad(\|e\|_2=1).                             \tag{4}
~~~

The additional estimate we need is linear in the derivative.

## Total variation of the balanced weights

For every direction $e$ of length one we claim

~~~math
             \boxed{\displaystyle
            \int p^2|\partial_e W|\le\int |\partial_e(f^2)|.}          \tag{5}
~~~

First consider a grid translate $w'$ of $w$, with the same translate $l'$ of $l$. Translation invariance makes $l'$ a convex combination of greedy marginals for $w'$. Write $`S=\{u:w_u>w'_u\}`$. Then

~~~math
                 \sum_{u\in S} w_u(l_u-l'_u)\ge0 .                    \tag{6}
~~~

To prove this, for $s>0$ put $`S_s=S\cap\{w\ge s\}`$. Consider any two greedy orders at $w,w'$, completing each by the missing elements of the union of the supports at the end. If a point outside $S_s$ precedes a point $u\in S_s$ in the order at $w$, its weight at $w$ is at least $w_u\ge s$, so its weight at $w'$ is at least its weight at $w$. Thus it strictly precedes $u$ at $w'$ too, since $w_u>w'_u$.

Consequently we can sort the order at $w'$ into the order at $w$ by adjacent swaps, with every swap between the two parts moving a member of $S_s$ earlier. For example insert successive required elements at the front of the remaining list. A swap within a part preserves the sum of the marginals in $S_s$, while a swap moving a member earlier can only increase that sum by submodularity. Completing the orders at zero can only add nonnegative marginals on $S_s$ for $w'$, and changes none there for $w$. This proves $l(S_s)\ge l'(S_s)$ for arbitrary convex combinations. Integration gives (6).

Write $f_u=f(u/m)$ and use primes for the translation. Balance and (6) yield

~~~math
 \begin{aligned}
     \sum_u l'_u(w_u-w'_u)_+
        &\le\sum_{u\in S}(l_u w_u-l'_u w'_u)
        \\ &\le\sum_u (f_u^2-(f'_u)^2)_+ .
 \end{aligned}                                                        \tag{7}
~~~

For a fixed vector $y$, take grid translations approaching $y$ in the rescaled coordinates, using the convention $w'(x)=w(x+y)$ in the limit. Multiply by $\det\Lambda/m^n$ and pass to the limit. The translated $\sqrt l$ converge to $p(x+y)$ away from the translated boundary, by balance and uniform convergence of $\sqrt w$. Boundedness and common compact support justify dominated convergence. This gives

~~~math
      \int p(x+y)^2(W(x)-W(x+y))_+\,dx
          \le\int(f(x)^2-f(x+y)^2)_+\,dx .
~~~

Take $y=\pm \epsilon e$, divide by $\epsilon$ and let $\epsilon\downarrow0$. The functions $W,f^2$ are Lipschitz and $p$ is continuous away from the boundary. Add the two inequalities to obtain (5).

## Upper bound for the loss of rank

Fix a test body $B$ of the form in (1), and thicken it to $B_\delta=B+\delta B_2^n$ for $\delta>0$. For $t>0$ set

~~~math
        w^-_u=\min_{v'\in\Lambda\cap mtB_\delta} w_{u+v'},\qquad
        \rho=\frac{Z_v(w^-)}{Z_v(w)} .
~~~

With $h_C(y)=\sup_{x\in C}\langle x,y\rangle$ the support function, we have

~~~math
   \limsup_{t\downarrow0}\limsup_{m\to\infty}\frac{1-\rho}{t}
       \le\int p^2 h_{B_\delta}(-\nabla W)
       \le H+\delta G\sqrt n .                                        \tag{8}
~~~

For the first inequality use (3) to bound $Z_v(w)-Z_v(w^-)$ by $`\sum l_u(w_u-w^-_u)`$. Replacing the grid minimum by the minimum of the squared extension on the full translate of $tB_\delta$ increases the bound. Uniform convergence, the almost everywhere limit of $l$ and $R\det\Lambda/m^n\to1$ give the bound

~~~math
          \int p(x)^2\left(W(x)-\min_{z\in tB_\delta}W(x+z)\right)\,dx
~~~

for the upper limit of $1-\rho$. Differentiability almost everywhere and the Lipschitz bound give the first inequality in (8).

The coordinate part contributes at most $b\sum_{j\in J}\int|\partial_j(f^2)|=ab(d-r)$ by (5). For the Euclidean part,

~~~math
       \int p^2\|P\nabla W\|_2
       =2\int fp\|P\nabla h\|_2
       \le 2\left(\int p^2\|P\nabla h\|_2^2\right)^{1/2}
       \le G\sqrt r .
~~~

The last step sums (4) over an orthonormal basis of the projection space. The energy matrix of $f$ is $(G^2/4)I_n$, since $\int gg'=0$ and $\int g^2=1$. Multiplication by $c\sqrt r$ gives the cost $Gcr$. Using the identity projection in the same calculation bounds the thickening term, proving (8).

## Choosing a body for the varying quotients

For each minimizing test, the first part of [LRR Appendix B](https://hexagonmath.org/pdf/2612.01564v1#page=41) gives a surjective homomorphism $Q_m:\Lambda\to\mathbb Z^d$ with this property. On every finite frequency set $E$ the dimension of the restrictions of the characters to the free face is at least $|Q_m(E)|$. This construction precedes the lattice determinant estimate in that appendix. Extend $Q_m$ linearly over the reals.

Choose $B_m$ for $Q_m$ by (1), rescaling both coefficients by a common factor to have $H=d$. The active coefficients are bounded since $a,G>0$. Pass to a further subsequence so that $r,J$ are fixed and the active coefficients and projections converge. The bodies converge in Hausdorff distance to a body $B$ of the same form, allowing zero coefficients in the limit. Its cost is still $d$. Inequality (8) holds for this $B$ as well. We only use the volume bound at $B_m$, where

~~~math
                   \mathop{\mathrm{vol}}_d(Q_m B_m)\ge V,\qquad
                        V=(\mathrm e/T)^d.
~~~

For every fixed $t,\delta>0$ the restrictions of the characters on

~~~math
                   E_m=\Lambda\cap mt(B+(\delta/2)B_2^n)
~~~

span a space of dimension at least $(mt)^d V(1-o(1))$. We verify the uniform counting step. Eventually $E_m$ contains $\Lambda\cap mt(B_m+(\delta/4)B_2^n)$. Let $\Pi_m$ project orthogonally off $\ker Q_m$, and put $\Gamma_m=\Lambda\cap\ker Q_m$ of rank $n-d$. Counting distinct $Q_m$ images is equivalent to counting distinct $\Pi_m$ projections. The projected lattice has covering radius at most that of $\Lambda$ by projection.

If $\Gamma_m$ has $n-d$ independent vectors of lengths at most $\sqrt m$, then every projected lattice point lifts with kernel component of norm at most $(n-d)\sqrt m$ by rounding in these vectors. The Voronoi cells of the projected lattice which meet $mt\Pi_m B_m$ have centers within a bounded distance of that set. Each center lifts into $E_m$. Indeed choose a point of $mt B_m$ with projection in the cell and round the difference in the kernel, at total distance $O(1)+(n-d)\sqrt m$ from this point. The number of such cells is at least

~~~math
        \frac{\mathop{\mathrm{vol}}_d(mt\Pi_m B_m)}
             {\det(\Pi_m\Lambda)}
           =(mt)^d\mathop{\mathrm{vol}}_d(Q_m B_m)\ge (mt)^d V .
~~~

The equality holds because $Q_m$ maps the projected lattice bijectively to $\mathbb Z^d$.

Otherwise $n-d>0$ and each fiber in $E_m$ contains $O(m^{n-d-1/2})$ points. Indeed partition its bounded region of diameter $O(m)$ in the fiber plane into $O(m^{(n-d)/2})$ cells of diameter less than $\sqrt m$. In each cell the lattice points span affine dimension at most $n-d-1$. Fixed positive minimum separation in $\Lambda$ gives $O(m^{(n-d-1)/2})$ points per cell. Since $E_m$ contains the lattice points of a ball of radius $mt\delta/2$, it contains $\gg m^n$ points, yielding $\gg m^{d+1/2}$ distinct projections. This proves the character count in both cases.

## Lower bound for the loss of rank

We detail how the volume enters the Taylor argument of [LRR Sections 7.4–7.6](https://hexagonmath.org/pdf/2612.01564v1#page=25). For each level $s>0$ use the initial Taylor exponents of the character span on $`\{w\ge s\}`$ in the coordinates of Section 7.4. Write an exponent as $(\alpha,\beta)$ with $\beta\in\mathbb Z_{\ge0}^d$ in the varying directions of the free face. The order depends only on $\alpha$, say $\ell(\alpha)$. Use the same coordinates and ordering for $`\{w^-\ge s\}`$. At fixed $s,\alpha$ let $U$ and $U^-$ be the two sets of $\beta$ so obtained, with $U^-\subseteq U$.

The initial exponent formula for $R_v$ assigns weight $`\exp(-T\ell(\alpha)/m)\,ds/Z_v(w)`$ per original exponent, defining a probability distribution on $(s,\alpha,\beta)$. Conditional on $s,\alpha$, the last coordinate is uniform on $U$. By the variation in the free directions in LRR (7.7),

~~~math
       \mathbb E\|\beta\|_1\le md/T,\qquad
       \rho=\mathbb E\frac{|U^-|}{|U|} .
~~~

In that variation giving the $d$ free coordinates an additional small weight increases the cost at rate $d$ and the selected basis orders at rates $`\|\beta\|_1`$. Only minimality is used. The formula for $\rho$ follows by using the same initial exponent formula for the reduced levels.

By the character count, the frequencies of $E_m$ yield at least $(mt)^d V(1-o(1))$ distinct pure initial exponents $(0,\beta)$ by elimination after restriction to the free face. Call their set of last coordinates $J_m$. As in LRR Section 7.5, the remaining allowance $mt(\delta/2)B_2^n$ supplies all pure exponents from $`\{0,1\}^d`$ by squarefree products of the character differences defining the free coordinates. Their supports are bounded independently of $m$ since the characters are taken from a fixed lattice basis. Initial exponents add under multiplication. Since adding any frequency in $\Lambda\cap mt B_\delta$ to the reduced level set stays in the original level set, we obtain

~~~math
                      U^-+J_m+\{0,1\}^d\subseteq U .
~~~

Apply Brunn–Minkowski to the unions of unit cubes based at $U^-$ and at $J_m$. Whenever $U^-$ is nonempty this gives

~~~math
      \kappa=|U|^{1/d}\ge |U^-|^{1/d}+\gamma,\qquad
         \gamma=mt V^{1/d}(1-o(1)),
~~~

with the same increment at every level. The union of unit cubes based at $U$ has volume $\kappa^d$ in the positive orthant. The simplex of that volume minimizes the integral of the sum of coordinates. Its mean is $d(d!)^{1/d}\kappa/(d+1)$, whereas the conditional mean on the cubes is the mean of $`\|\beta\|_1`$ plus $d/2$. Thus

~~~math
           \mathbb E\kappa\le
                 \frac{d+1}{(d!)^{1/d}}\left(\frac mT+\frac12\right).
~~~

Even if $U^-=\varnothing$, we have $|U^-|/|U|\le (1-\gamma/\kappa)_+^d\le\kappa/(\kappa+d\gamma)$. Jensen's inequality gives $1-\rho\ge d\gamma/(\mathbb E\kappa+d\gamma)$. Consequently

~~~math
  \liminf_{t\downarrow0}\liminf_{m\to\infty}\frac{1-\rho}{t}
      \ge \frac{dT(d! V)^{1/d}}{d+1}
       =d\,\frac{\mathrm e(d!)^{1/d}}{d+1}>d .                          \tag{9}
~~~

The strict inequality follows from $`\ln(d!)\ge\int_1^d\ln x\,dx>d\ln(d+1)-d`$. The lower bound is independent of $\delta$. Sending $\delta$ to zero in (8), where $H=d$, contradicts (9). This proves (2).
