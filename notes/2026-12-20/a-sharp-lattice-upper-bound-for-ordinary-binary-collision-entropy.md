# A sharp lattice upper bound for ordinary binary collision entropy

For every integer relation lattice, its log covolume plus $\ln 2$ per remaining dimension bounds the collision entropy of the binary sum. The constant is exact on independent bits. We give a strict improvement whenever the projection mixes coordinates, and a second bound with $\ln\sqrt\pi+o(1)$ per dimension when the projected coordinates are small.

For the [first return question](the-first-return-of-the-normalized-binary-collision-count.md#the-finite-question), failure to return forces simultaneous inequalities at every width and threshold. At the full-word collision rate, a fully active minimizing lattice at any tested width must have codimension greater than $1.21$ times the injective prefix length, for sufficiently small rates. We give sufficient conditions for a return at a specified width. We do not prove that one of those conditions must occur.

## Any list in an abelian group

Let $x_0,\ldots,x_{m-1}$ be arbitrary elements of an abelian group. Take independent fair bits $X_i$ and an independent copy $X'_i$ of the whole list. Put

~~~math
 \Lambda=\{z\in\mathbb Z^m:\textstyle\sum_i z_ix_i=0\},\qquad
 K=-\ln\Pr(X-X'\in\Lambda).
~~~

For **any** sublattice $L\subseteq\Lambda$ of codimension $d=m-\mathop{\rm rank} L$, let $D=(\mathop{\rm span} L)^\perp$, let $\Pi$ project orthogonally onto $D$ and put $`\lambda_i=\|\Pi e_i\|^2`$. Thus $\sum_i\lambda_i=d$. Use Euclidean covolume in the real span and determinant one in rank zero.

**Theorem.** There are absolute constants $c,C>0$ such that both bounds hold,

~~~math
 \boxed{\begin{aligned}
     K&\le\ln\det L+d\ln2-c\sum_i\lambda_i(1-\lambda_i),
          \\ K&\le\ln\det L+d\ln\sqrt\pi+C\sum_i\lambda_i^2 .
 \end{aligned}}                                                     \tag{1}
~~~

In the first bound the subtracted sum is the sum of squares of all off-diagonal entries of $\Pi$, by $\Pi^2=\Pi$. It vanishes precisely for a coordinate projection. The leading coefficient $\ln 2$ cannot decrease in general, by taking $L=0$ and distinct binary sums. The coefficient $\ln\sqrt\pi$ in the second bound is also sharp in the limit of small diagonal entries. For $m$ copies of $1$ in $\mathbb Z$, take $L=\Lambda$. Then $\det L=\sqrt m$, $d=1$, $\lambda_i=1/m$ and the collision probability is $4^{-m}\binom{2m}{m}\sim1/\sqrt{\pi m}$.

The [Shannon entropy method](random-binary-masks-recover-the-lattice-cost-for-every-list.md) obtains a log determinant plus $O(d)$ by adding noise in a fundamental region. Here we integrate the binary characteristic function directly.

## A central section of the characteristic function

Writing $`w(t)=\cos^2(\pi t)\mathbf 1_{\{|t|\le1/2\}}`$, we have

~~~math
          e^{-K}\ge\frac{1}{\det L}\int_D\prod_i w(y_i)\,dy .        \tag{2}
~~~

To see this, first replace $\Lambda$ by $L$, which can only lower the probability. Put $L_0=\mathbb Z^m\cap\mathop{\rm span} L$. The probability for $L$ is at least the probability for $L_0$ divided by $[L_0:L]$. Indeed each coset modulo $L_0$ splits into that many cosets modulo $L$, so apply Cauchy–Schwarz to their probabilities.

The orthogonal projection of $\mathbb Z^m$ onto $D$ is a lattice of determinant $1/\det L_0$, by completing a basis of the primitive lattice $L_0$ to an integer basis and projecting the extra rows. Its dual is $D\cap\mathbb Z^m$ of determinant $\det L_0$. The collision probability modulo $L_0$ is the Haar average on $D/(D\cap\mathbb Z^m)$ of $\prod_i\cos^2(\pi y_i)$, by integrating the characters of the projected difference. The open cube of side one about zero meets $D$ in a set injecting into this torus. Its boundary contributes zero, so restriction gives (2), since $\det L=[L_0:L]\det L_0$.

We use log-concavity of marginals of log-concave functions. Here is the elementary integral argument for the functions needed below. To integrate out one real variable, take two positive-mass slices $a,b$ at two parameter values, with integrals $A,B$. Transport $a/A$ increasingly to $b/B$ by matching distribution functions, writing $T$ for the transport. On the interiors of the supporting intervals $T'=Ba/(Ab(T))$. At parameter fraction $0<\theta<1$, integrate over $u=(1-\theta)t+\theta T(t)$. The integrand is at least $a(t)^{1-\theta}b(T(t))^\theta$, and the derivative $du/dt$ is at least $(T')^\theta$. Integration gives $A^{1-\theta}B^\theta$. Zero-mass slices are immediate. Iterate in orthonormal coordinates. All functions used here are continuous and positive on the interiors of their convex supports with integrable slices, or restrictions to such interiors.

## A quantitative comparison with a Gaussian

Use the two probability densities

~~~math
              f(t)=2w(t),\qquad g(t)=2e^{-4\pi t^2}.
~~~

There is a $`t_*\in(0,1/2)`$ such that $f>g$ for $`0<|t|<t_*`$ and $f<g$ for $`|t|>t_*`$. Indeed on $(0,1/2)$ the log ratio has derivative $2\pi(4t-\tan(\pi t))$. The ratio $\tan(\pi t)/t$ increases strictly from $\pi$ to infinity, and $f/g$ tends to zero at $1/2$. In particular $f(t)-g(t)\gg t^2$ near zero.

Start with $`\int_D\prod_i g(y_i)\,dy=2^{m-d}`$ and replace the factors one by one by $f$. We prove that the factor of increase at position $i$ is at least $\exp(c\lambda_i(1-\lambda_i))$. The assertion follows immediately for $\lambda_i=0$ since $f(0)=g(0)$, and for $\lambda_i=1$ since $e_i\in D$ and both integrals are one.

Write $\lambda=\lambda_i\in(0,1)$, $q=(1-\lambda)/\lambda$, $E=D\cap e_i^\perp$ and $a=\Pi e_i/\lambda-e_i$. Then $a\perp E$, $a_i=0$ and $`\|a\|^2=q`$. Use the section parametrization $y=z+t(e_i+a)$ with $z\in E$. If the other current factors are $`h_k\in\{f,g\}`$, put

~~~math
             H(t)=\int_E\prod_{k\ne i} h_k(z_k+t a_k)\,dz .
~~~

The change multiplies the integral by $\int fH/\int gH$, since the constant Jacobian cancels. We need both estimates

~~~math
 \begin{aligned}
 &e^{\pi^2 q t^2}H(t)\text{ is even and nonincreasing in }|t|,
             \\ & H(t)\ge H(0)(1-C_0qt^2).
 \end{aligned}                                                       \tag{3}
~~~

For the first, $e^{\pi^2 u^2}h_k(u)$ is log-concave for either choice, by differentiating on the interior. Use $`\|z+ta\|^2=\|z\|^2+qt^2`$ to write the integrand after multiplication by $e^{\pi^2qt^2}$ as a product of these log-concave functions and $`e^{-\pi^2\|z\|^2}`$. Its integral is log-concave and even, which proves the assertion.

For the second assertion assume $qt^2\le1/4$, as we can take $C_0\ge4$. By evenness and Cauchy–Schwarz,

~~~math
       H(t)\ge\int_E\prod_{k\ne i}
            \sqrt{h_k(z_k+t a_k)h_k(z_k-t a_k)}\,dz .
~~~

On the support of the integrand at zero, a Gaussian factor changes by a ratio $e^{-4\pi t^2a_k^2}$. For a cosine factor and $|v|\le1/2$, $|u|<1/2$, we have

~~~math
       \sqrt{f(u+v)f(u-v)}
                 =\big(f(u)-2\sin^2(\pi v)\big)_+ .
~~~

Indeed the product of the two cosines is $\cos^2(\pi u)-\sin^2(\pi v)$, which is nonpositive if either shifted argument leaves the interval. Under the probability on $E$ proportional to the integrand at zero, for each cosine factor we have

~~~math
                         \mathbb E[1/f(z_k)]\le1 .
~~~

When $z_k$ vanishes identically the value is $1/2$. Otherwise its marginal density is proportional to $f(u)$ times an even log-concave function, by integration on parallel sections. This second factor is nonincreasing in $|u|$ and $1/f(u)$ is nondecreasing there on the support. Their covariance for the density $f$ is nonpositive and $\int_{-1/2}^{1/2}(1/f)f=1$, proving the bound. Now use $1-\prod r_k\le\sum (1-r_k)$ for ratios in $[0,1]$, with $v=t a_k$ and $\sin^2(\pi v)\le\pi^2 v^2$. This proves the second half of (3).

Since $\int(f-g)=0$,

~~~math
                \int (f-g)H=\int(f-g)(H-H(t_*)).
~~~

The integrand on the right is nonnegative everywhere. Restrict to $0<t<c_0/\sqrt{1+q}$ for a sufficiently small absolute $c_0$. Here $f-g\gg t^2$, $H(t)\ge H(0)/2$ and, by (3),

~~~math
 H(t)-H(t_*)\ge H(t)(1-e^{-\pi^2 q(t_*^2-t^2)})
                           \gg H(0)q/(1+q).
~~~

Thus the difference of integrals is at least a constant times $H(0)q/(1+q)^{5/2}$, whereas $\int gH\ll H(0)/\sqrt{1+q}$ by (3). The relative gain is at least a constant times $q/(1+q)^2=\lambda(1-\lambda)$. Multiplying over all replacements and dividing by $2^m$ proves the first bound in (1) by (2).

## Small projected coordinates

Write $h(t)=w(t)e^{\pi^2 t^2}$. This is an even log-concave function between zero and one. For a centered Gaussian $Z$ on $D$ of covariance $(2\pi^2)^{-1}\mathrm{Id}$,

~~~math
       \int_D\prod_i w(y_i)\,dy
         =\pi^{-d/2}\mathbb E\prod_i h(Z_i)
         \ge\pi^{-d/2}\prod_i\mathbb E h(Z_i).
~~~

Indeed condition on one nonconstant coordinate. The conditional expectation of the remaining factors is even log-concave in this coordinate by Gaussian regression and the marginal argument above. Thus its covariance with $h$ of that coordinate is nonnegative, since both are nonincreasing in absolute value. Iterate, omitting constant coordinates.

The Taylor expansion at zero gives $1-h(t)\le C_1 t^4$ globally, so $1-\mathbb E h(Z_i)\ll\lambda_i^2$. Also $\mathbb E h(Z_i)$ is bounded below by a positive constant uniformly for $\lambda_i\in[0,1]$, by restriction to $|Z_i|\le1/4$. This proves the second inequality in (1) using (2).

## Consequences at all prefix widths

Return to an $n$-bit odd prime $p$ with $x$ of multiplicative order at least $n$. The labels are $1,x,\ldots,x^{n-1}$. Write $C_j$ for the collision probability on the first $j$ positions, $K_j=-\ln C_j$, $s=K_n/n$ and $b=\lfloor\ln2/s\rfloor$. Fix any injective prefix of length $i$, so $K_i=i\ln2$. Consider the nontrivial range

~~~math
               M=4^b i\lt n,\qquad
               t=s+\frac{i}{M}(\ln2-s).
~~~

The desired return by $M$ is $K_j\le js+i(\ln2-s)$ for some $i<j\le M$. At $M$ the target is exactly $Mt$. We treat sufficiently small $s>0$ and put $`L_*=\ln(1/s)`$.

For the lattice $\Lambda_j$ of relations on the first $j$ positions let $L_j(v)$ be the greatest-rank minimizer in

~~~math
        B_j(v)=\min_{A\subseteq\Lambda_j}
              \big(\ln\det A+(j-\mathop{\rm rank}A)v\big).
~~~

Write $d_j(v)$ for its codimension. Call a coordinate active if some member of $L_j(v)$ is nonzero there. Recall the [nesting and shift properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Translated copies of a minimizer belong to the minimizer at any containing width and any larger or equal threshold. A nonzero minimizer uses both endpoints. At an active coordinate $\lambda_a\le1-e^{-2v}$ by the rank-one quotient bound. This last fact and the [active determinant estimate (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) follow by comparing the minimizer with its kernel at the coordinate and applying Hadamard to the projected active coordinate lattice.

If there is **no** return, then for every $i<j\le M$,

~~~math
              B_j(\ln2)\ge K_j>js+i(\ln2-s).                         \tag{4}
~~~

In particular $B_i(\ln2)=i\ln2$ by (1) and comparison with the zero lattice. More precisely for every $v\ge0$ and the diagonal entries at $L_j(v)$,

~~~math
 B_j(v)+(\ln2-v)d_j(v)-c\sum_a\lambda_a(1-\lambda_a)
               >js+i(\ln2-s).
~~~

When all sites are active, (1) and $B_j(v)\le jv$ give

~~~math
       j(v-s)+(\ln\sqrt\pi+2Cv-v)d_j(v)>i(\ln2-s).                    \tag{5}
~~~

At $v=s$, this requires $d_j(s)>(\ln2/\ln\sqrt\pi-o(1))i>1.21i$ as $s\to0$.

## A sufficient condition for a return

**Theorem.** Fix any $A>\ln\pi$. For sufficiently small $s$ set

~~~math
                  W=\lfloor (1-A/L_*) M\rfloor .
~~~

If $L_W(t)$ is active at every position, then $K_M\le Mt$. In particular the return holds if **any** positive-rank sublattice of $\Lambda_{\lfloor W/2\rfloor}$ has log determinant per rank at most $t$.

Consequently, failure at $M$ forces the following simultaneous structure.

* Every positive-rank relation lattice at every width through $\lfloor W/2\rfloor$ has log determinant per rank strictly greater than $t$.
* At each $j\le W$ where $L_j(t)$ is nonzero, it has a run of at least $W-j+1$ consecutive inactive positions between active ones. Indeed each active site covers a block of $W-j+1$ positions by translation into width $W$, and the endpoints are active. A shorter maximum gap would give full coverage.

This is a condition on lattice determinants and projections only. In particular no upper bound on the degree or on its logarithm is needed. We use concavity of the log volume of consecutive shifts to pay for the codimension term in (1).

### Obtaining consecutive shifts

We give the argument for $0\lt v\le1/40$ and any fully active width $u$ with $u+d_u(v)\le M$. The active determinant bound and $\ln\det L_u(v)\le uv$ give

~~~math
       d_u(v)\ln\frac1{1-e^{-2v}}\le 2uv,
        \qquad d_u(v)\le\frac{2uv}{\ln(1/(2v))}\le\frac{u}{58}.       \tag{6}
~~~

The codimensions at subsequent widths are nonincreasing, since one extra shift of a row hitting the last site adds an independent vector. They remain positive through $M$, since a full-rank lattice in the kernel has determinant at least $p$ whereas $Mv\lt\ln p$. Thus at some $u\le h\lt u+d_u(v)$ we have $d_h(v)=d_{h+1}(v)=D\ge1$. The [equal codimension argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a primitive integer polynomial $Q$ of degree $D$, with both ends nonzero and $Q(x)=0\bmod p$, such that $L_h(v)$ consists of all integer combinations of its $k=h-D$ consecutive shifts. Indeed its saturation index divides $p$ and is at most its determinant, which is less than $p$. Its span and its one-place translate together gain only one dimension, which gives the consecutive polynomial shifts.

Put $H=\ln M(Q)$ for the logarithmic Mahler measure, and let $F(l)$ be the log volume of the first $l$ shifts of $Q$, with $F(0)=0$. The increments of $F$ are the logarithms of the successive orthogonal lengths in Gram–Schmidt. These lengths are nonincreasing, since shifting the preceding best approximation by one place gives an admissible approximation at the next step. Thus $F$ is concave. Each length is at least $e^H$ by Jensen and Parseval applied to the multiple with monic quotient. Comparison with the zero lattice gives

~~~math
                 kH\le F(k)\le kv,\qquad
                 \frac kD\ge\frac{\ln(1/(2v))}{2v}-1>\frac1{2v},      \tag{7}
~~~

where the ratio uses (6) and $D\le d_u(v)$. Both extreme coefficients of $Q$ have magnitude one since $H\le v<\ln2$. Take $Q$ monic.

### Paying for the codimension at the target width

Set $l=\lfloor D/(2v)\rfloor\lt k$, $N=M-D$ and $r=N/k\ge1$. The [block determinant bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives $F(l)\ge(D/2)\ln\lfloor(l+D)/D\rfloor$. It applies to the lattice of shifts at any width, since monic division gives saturation and each block of $D$ consecutive projected coordinates is independent by the nonzero constant term. Since $\lfloor(l+D)/D\rfloor\ge1/(2v)$,

~~~math
             F(l)-lv\ge D\,a(v),\qquad
             a(v)=\tfrac12\left(\ln\frac1{2v}-1\right)>0 .
~~~

Use the secant through $l,k$ for the concave function $F$ and apply (7). This gives

~~~math
 \begin{aligned}
       F(N)&\le F(k)+\frac{N-k}{k-l}\big(F(k)-F(l)\big)
        \\ &\le Nv-\frac{N-k}{k-l}\big(F(l)-lv\big)
         \le Nv-(r-1)D\,a(v).
 \end{aligned} \tag{8}
~~~

In width $M$ the $N$ shifts of $Q$ span a lattice of relations containing every translate of $L_h(v)$, hence every translate of $L_u(v)$. Each position is covered by some translated copy of the fully active $L_u(v)$. Projecting off the larger span can only decrease the length of the projected coordinate vector. Thus all diagonal entries for the $N$ shifts are at most $1-e^{-2v}\le2v$. Their sum is $D$. Applying both estimates in (1) and using (8),

~~~math
         K_M\le Nv-D\big((r-1)a(v)-\min(\ln2,\ln\sqrt\pi+2Cv)\big).     \tag{9}
~~~

Now take $u=W$ and $v=t$. We have $t=s+4^{-b}(\ln2-s)=s(1+o(1))$. By (6),

~~~math
  u+d_u(t)\le W+O(Ms/L_*)\lt M,\qquad
  r-1=(M-h)/k\ge (A-o(1))/L_*,\qquad a(t)=L_*/2+O(1).
~~~

Since $A>\ln\pi$, the expression in parentheses in (9) is positive for small $s$. This proves $K_M\le Nt\le Mt$.

A nonzero minimizer at width $\lfloor W/2\rfloor$ suffices since all translates together use every position at $W$. Any lattice of positive rank and average log determinant at most $t$ makes that minimizer nonzero by comparison with zero and the tie convention.

## The prefix from the first repeated integer reading

Now choose $i$ by the optional rule in the [first return question](the-first-return-of-the-normalized-binary-collision-count.md#the-finite-question). It is the largest length before the first failure of injectivity for coefficients from $0$ to $2^{l+1}$ at length $l$. At each $1\le w\le M/4$ set

~~~math
         y=\frac wi,\qquad B=\min\{L_*,\ln(1+y)\},\qquad
         v_w=s+\frac{B}{48y}.
~~~

A nonzero $L_w(v_w)$ already implies $K_M\le Ms$. Thus, if there is no return, every positive-rank integer relation lattice at each such width has average log determinant **strictly above** $v_w$. At widths comparable to $i$ the additional threshold stays bounded below by a positive constant even as $s$ tends to zero.

To prove this write $v=v_w$. We have $\ln(1+y)/y\le(1+y)^{-1/2}$, by $2\sinh(a/2)\ge a$ with $a=\ln(1+y)$. Since $`s\le \sqrt s\,e^{-B/2}`$, for sufficiently small $s$ this gives

~~~math
              v\le(\sqrt s+1/48)e^{-B/2}\le e^{-B/2}/40 .
~~~

A nonzero minimizer gives full coverage at $u=2w$. By (6), $u+d_u(v)\le(59/29)w\le(59/116)M$. This permits (7)–(9), with $k\le h\le(59/29)w$ and $1/r=(h-D)/(M-D)\le h/M\le59/116$. The degree $D$ must be at least $i$. Otherwise $Q$ has length $D+1\le i$ and coefficients of magnitude at most $2^De^H<2^{D+1}$ by the elementary symmetric functions. Its positive and negative parts give equal readings contrary to the choice of $i$.

Finally $a(v)\ge(\ln20-1)/2+B/4$, so

~~~math
         (1-1/r)a(v)-\frac{\ln2}{r}
           \ge\frac{57}{116}\left(\frac{\ln20-1}{2}+\frac B4\right)
                              -\frac{59}{116}\ln2
           \ge\frac B{10}.
~~~

By (9) and $D\ge i$,

~~~math
        \frac{K_M}{N}\le v-\frac{D B}{10k}
              \le v-\frac{iB}{48w}=s .
~~~

This gives $K_M\le Ms$. These results leave open whether a return always occurs for sufficiently small $s$. In particular the lattice argument by itself does not rule out a whole initial interval with every positive-rank lattice strictly above the indicated thresholds.
