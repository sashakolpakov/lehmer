# The curvature of ordinary subset counts on a growing box

## A test on one circle of integers

Let $p$ be an odd $n$-bit prime and let $x$ have order at least $n$. Count **ordinary subsets** of the first $n$ powers, using each power at most once. Write

~~~math
      B(v)=\#\left\{I\subseteq[0,n):\sum_{i\in I}x^i=v\bmod p\right\},
            \qquad
      s=\frac1n\ln\#\{v:B(v)>0\}.
~~~

Take a uniform subset and let $Y$ be its sum. Thus $Y$ has probabilities $B(v)/2^n$. We give consequences that would have to hold if no uniform positive lower bound for $s$ exists.

**Theorem.** If uniform exponential growth fails, then at **every sufficiently large bit length** there are eligible inputs, chosen as a sequence with $s\to0$, on which all the following hold. Let $A>0$ and the positive integer $r$ be arbitrary fixed constants. With probability tending to one,

* All counts $B(Y+j)$ for $|j|\le A/\sqrt s$ are positive. Uniformly on this interval,

~~~math
       \frac{B(Y+j-1)B(Y+j+1)}{B(Y+j)^2}=1-8s+o(s).                   \tag{1}
~~~

* The matrix of counts
  $\big(B(Y+i-j)\big)_{|i|,|j|\le A/\sqrt s}$
  with indices in increasing order has **every minor of size at most $r$ strictly positive**. Rows and columns can be chosen after seeing $Y$.
* For each $|j|\le A/\sqrt s$ the polynomial
  $\sum_{l=0}^r\binom rl B(Y+j+l)z^{r-l}$
  has $r$ simple real negative roots.

For (1) the maximum absolute error divided by $s$ tends to zero in probability. The same sequence works for all fixed parameters. It follows that to prove uniform growth it suffices to force a nonpositive minor of some fixed bounded size with probability bounded away from zero on all sufficiently small-$`s`$ inputs at an unbounded sequence of bit lengths. This sufficient assertion remains open. We also give a shorter equivalent test using just the curvature at $Y$ below.

The calculations use a whole box of translations by the first few powers. The [Hermite profile for ordered sums](hermite-polynomials-in-the-counts-after-forcing-several-powers.md) concerns a different array in which one changes the length together with the target. Here the binary word length, the positions and the prime are fixed throughout the comparison.

## The reductions and what is measured on them

For the proof start with nontorsion units $\beta$ with $H=\ln M(\beta)\to0$, degree $d$, and lengths $n$ satisfying

~~~math
             d\ln(6n)/n=O_C(H^C)\qquad
                                    \text{for every fixed }C>0.       \tag{2}
~~~

It suffices to prove the conclusions under these conditions at any $n$-bit prime admitting a reduction $x$ of $\beta$. Indeed, if growth fails, then the infimum of the positive log measures is zero by the [fixed-density comparison](one-fixed-density-and-the-square-of-the-endpoint-distance.md#comparing-two-finite-cyclic-minima). At each sufficiently large $n$ take a unit of minimum positive log measure through degree $\lfloor\sqrt n\rfloor$. The [degree lower bound](https://arxiv.org/abs/1211.3110) implies (2). The [degree-one prime estimate](../2026-12-11/at-what-prime-size-a-small-mahler-measure-is-visible-in-ordinary-binary-sums.md#count-reductions-in-the-field-generated-by-the-multiplier) at $2^{n-1}$ applies since $d\ln(2d)=o(n)$ and $H\le1$ eventually.

Any nonzero difference of readings of integer words of length $n$ with total absolute coefficients at most $3n$ per word has absolute norm at most $(6n)^d e^{nH}=\exp(o(n))<p$. Thus the readings are preserved exactly by reduction, since reduction to zero forces divisibility of the norm by $p$. This includes all translates used below, and the first $n$ powers remain distinct. The [embedding box bound](two-limiting-profiles-for-the-forced-first-power.md#information-at-the-first-position) gives $s\le H+d\ln(8(1+n))/n$. For the reverse bound, (8) of the [first digit argument](predicting-the-first-binary-digit-to-every-fixed-order.md#interpolating-an-entropy-test) implies $I(X_0;Y_n)\ge H-O_C(H^C)$ for every fixed $C$, by testing after adjoining the independent tail. Since this increment is at most the mean entropy per position, we have

~~~math
                         s=H+O_C(H^C)                                \tag{3}
~~~

for every fixed $C$. This also holds at every length comparable to $n$ through $n$.

## Simultaneous approximation on a box

Use the notation of [the sign predictor](predicting-the-first-binary-digit-to-every-fixed-order.md#the-estimate), in particular $u_i=T^i u$, $\rho=1-e^{-2H}$, $P_{ij}=\langle u_i,u_j\rangle$ and $Z=\sum_{j\ge0}u_jX_j$. Work first with native readings at $\beta$. Use $B$ for their counts and $Y$ for the random reading. Fix a positive integer $m$ and write

~~~math
      \lambda=2\sqrt\rho,\qquad
      W t=\sum_{i\lt m} t_i u_i/\sqrt\rho,\qquad
      K=W^{\mathsf T}W,\qquad G=-W^{\mathsf T}Z,
      \qquad F(t)=\exp\big(t^{\mathsf T} G-t^{\mathsf T}Kt/2\big).
~~~

The matrix $K$ has entries of magnitude at most one and $K_{00}=1$. The vector $G$ is bounded in probability by its second moments. For integer vectors $h$ set

~~~math
       f(h)=\frac{B(Y+\sum_{i\lt m}h_i\beta^i)}{B(Y)},\qquad
       \Delta_i f(h)=f(h+e_i)-f(h).
~~~

We prove for each fixed multi-index $\alpha$ and $A>0$,

~~~math
 \boxed{\displaystyle
    \max_{\|\lambda h\|_\infty\le A}
       \left|\lambda^{-|\alpha|}\Delta^\alpha f(h)
                         -\partial^\alpha F(\lambda h)\right|
                                   \longrightarrow0
                         \quad\text{in probability}.}                 \tag{4}
~~~

In particular all these translates have positive counts with probability tending to one. We use the extra tail signs to express $G$. Conclusions about the counts alone then hold for $Y$ with its original law. For the curvature we will use the stronger local statement

~~~math
  \max_{\|\lambda h\|_\infty\le A}
    \left|\lambda^{-2}\Delta_i\Delta_j\ln f(h)+K_{ij}\right|
                                    \longrightarrow0
                         \quad\text{in probability}.                  \tag{5}
~~~

Both statements also hold if one fixes the first sign to be negative before sampling and counting, with $G$ defined using this sign. This last version counts the powers $x,\ldots,x^{n-1}$.

## Likelihoods of a short prefix

Given a reading $y$ of positive mass and the independent infinite tail signs past the word, write $z(y)$ for the resulting vector $Z$. This is well-defined because the finite projection is determined by the reading. On translating the reading by $\sum h_i\beta^i$, the new state, whenever attainable, is $z(y)+W(\lambda h)$, since binary digits correspond to signs by a factor two.

For a prescribed prefix of signs $a_0,\ldots,a_{j-1}$ write

~~~math
       z_j(y,a)=T^{-j}\left(z(y)-\sum_{\ell\lt j}u_\ell a_\ell\right).
~~~

If that prefix is feasible, this is the state of the suffix including its independent tail. Let $U_j(y,a)$ denote the conditional mean of $X_j$ at that reading and prefix. It is the first-sign predictor for the suffix, by subtracting the known prefix and rescaling.

Fix an integer $D>|\alpha|+m+5$, also greater than five. Choose the polynomial $g$ in (1) of the [first digit estimate](predicting-the-first-binary-digit-to-every-fixed-order.md#the-estimate) at sufficiently high order. Call a reading and tail good if every prefix of length at most $m$ is feasible and

~~~math
            |U_j(y,a)-g(z_j(y,a))|\le\lambda^D
                \qquad(j\lt m,\ a\in\{-1,1\}^{j}).
~~~

For any prescribed fixed $B_0>0$, the polynomial order can be chosen so the bad probability is $O(\lambda^{B_0})$. Here is why this holds simultaneously for all prefixes. Along a randomly sampled prefix, the error bound fails with probability $O(\lambda^{B_0})$ by (1), (2) and Markov. Also $|U_j|>1/2$ on that path has probability $O(\lambda^{B_0})$ by (3) of the predictor estimate and the moment bounds of the linear term. If any branch of the prefix tree first violates either condition, the earlier splits on its path have both probabilities at least $1/4$. Its preceding prefix has conditional probability at least $4^{-m}$. An impossible prefix would require an earlier such violation. Average over the sampled path, including the fixed independent tail in the conditioning. This proves the claim.

For the initial random reading put $z=Z$ and consider the whole bounded box of real arguments $t$, slightly enlarged beyond the region of (4). Uniformly for each fixed number of derivatives in $t$, by [translation stability (9)](predicting-the-first-binary-digit-to-every-fixed-order.md#stability-of-the-polynomial-under-translations),

~~~math
  g\left(T^{-j}\left(z+Wt-\sum_{\ell\lt j}u_\ell a_\ell\right)\right)
              = \langle u_j,z+Wt\rangle+O_{\Pr}(\rho)
                                      \qquad\text{in }C^r(t).          \tag{6}
~~~

Indeed the unperturbed suffix state $T^{-j}(z-\sum_{\ell<j}u_\ell X_\ell)$ has the original state law. The finitely many possible changes of prefix have bounded norm, and so do the columns of $T^{-j}W$. The linear prefix term is $O_m(\rho)$. Also $`\|T^{-\mathsf T}-T\|\ll\rho`$ by $TT^{\mathsf T}=I-uu^{\mathsf T}$. Thus $`\|(T^{-j})^{\mathsf T}u-u_j\|\ll_m\rho^{3/2}`$ by telescoping. Its scalar product with $z$ has the same order in $L^2$ by identity covariance. These estimates prove (6). In particular the functions there are $O_{\Pr}(\lambda)$ in every fixed $C^r$ norm.

## Moving a single bit and reaching the whole box

For a sign list $a$ of length $i+1\le m$ let $p_a(y)$ be its conditional probability. At a good point these probabilities are products of $(1+a_j U_j(y,a))/2$ for $j\le i$. Define their smooth approximants $`p_a^*(t)`$ by using the left side of (6) instead of $U_j$, including the shift $Wt$ in the state. At a good translate with $t=\lambda h$ the difference is $O_m(\lambda^D)$ on the event where (6) is uniformly small.

Take two lists $a^-,a^+$ with all preceding signs negative and opposite last signs at $i$. Changing just this last bit is a bijection, so that

~~~math
        B(y)p_{a^-}(y)=B(y+\beta^i)p_{a^+}(y+\beta^i).                 \tag{7}
~~~

In particular at a good point where all split probabilities are at least $1/4$ the new reading is attainable and its mass is at least $4^{-m}$ times the old mass, whether or not the new point is good. The same is true for a backward step by reversing the roles.

Fix a large constant $C$ and restrict initially to the event that the norms in the last sentence after (6) are at most $C\lambda$. This has arbitrarily high probability for sufficiently large $C$. On edges with both ends good, (7) shows that the absolute log mass change is $O_{C,m}(\lambda)$. Along coordinate paths of length $O_{A,m}(1/\lambda)$ from zero within the enlarged box, every mass through the first bad point is therefore at least a fixed positive multiple of the initial mass. This includes the last edge by the preceding paragraph.

For each fixed $h$ the translation of the reading is injective and leaves the tail law unchanged. Thus the probability that its translate is bad and has mass at least that fixed multiple of the original mass is $O_{C,A,m}(\lambda^{B_0})$. There are $O_{A,m}(\lambda^{-m})$ possible translates. Take $B_0>m$ and send $C$ to infinity after the limit. With probability tending to one all points of the enlarged box are good. This argument uses only boundedly many prescribed coordinate directions and allows the number of steps in each to grow.

## Finite differences of every fixed order

Define on the enlarged real box

~~~math
       L_i(t)=\ln p_{a^-}^*(t)-\ln p_{a^+}^*(t+\lambda e_i).
~~~

The functions are well-defined with probability tending to one. By (6) and expansion of the logarithms,

~~~math
     L_i(t)=-2\langle u_i,z+Wt\rangle+O_{\Pr}(\lambda^2)
          =\lambda\big(G_i-(Kt)_i\big)+O_{\Pr}(\lambda^2)
                                                   \quad\text{in }C^r. \tag{8}
~~~

The earlier signs contribute differences at distance $\lambda$ of functions with derivatives $O_{\Pr}(\lambda)$. The final sign contributes the two equal first-order terms. By (7) on the box,

~~~math
                  \Delta_i\ln f(h)=L_i(\lambda h)+O_m(\lambda^D).
~~~

Summing along the paths proves $\ln f(h)=\ln F(\lambda h)+o_{\Pr}(1)$ uniformly since $f(0)=1$ and the one-step error against $\ln F$ is $O_{\Pr}(\lambda^2)$. The supremum of $|\ln F|$ is bounded in probability. Every further difference divided by $\lambda$ on a smooth function is an average of a partial derivative. Thus for every fixed multi-index of positive order less than $D$, the corresponding normalized difference of $\ln f$ converges uniformly in probability to the same derivative of $\ln F$ at the grid points. This proves (5).

For the same conclusion on $f$ itself, write $\Delta_i f(h)/\lambda=f(h)A_i(h)$. Here $A_i$ differs by $O_m(\lambda^{D-1})$ from the restriction of $(e^{L_i(t)}-1)/\lambda$, which equals $\partial_i\ln F(t)+O_{\Pr}(\lambda)$ in every fixed $C^r$. Use the discrete product rule
$\Delta_j(uv)(h)=u(h+e_j)\Delta_jv(h)+v(h)\Delta_j u(h)$
and induction. The errors still vanish because $D>|\alpha|+1$, and bounded grid shifts change the smooth limits by $o_{\Pr}(1)$. This proves (4).

If we first condition on $X_0=-1$, the preceding high-probability conclusions persist since the conditioning has probability $1/2$. The new counts equal $B(y)p_{(-1)}(y)$. Multiplying $f$ by $p_{(-1)}(y_h)/p_{(-1)}(Y)$, where $y_h=Y+\sum h_i\beta^i$, changes none of (4)–(5). This factor is one plus $O_{\Pr}(\lambda)$ in each fixed smooth norm via its approximant, with uniform grid error $O(\lambda^D)$. This proves the assertion for the suffix.

## Consequences on a line

Take $m=1$. Now $K=1$ and $F(t)=e^{tG-t^2/2}$ with scalar $G$ bounded in probability. By (3), $\lambda^2\sim8s$. Taking the centered version of (5) and exponentiating proves (1).

For the matrix claim fix a size $q\le r$ and any increasing lists of row and column positions in the indicated interval. Write their scaled coordinates as $a_i,b_j$ in the grid of spacing $\lambda$. Divide the determinant of the normalized entries by the two positive Vandermonde products $\prod_{i<j}(a_j-a_i)(b_j-b_i)$. The result is the determinant after successive divided differences in the rows and columns, using the first $i$ row nodes and first $j$ column nodes at entry $(i,j)$. This follows by triangular operations, since the coefficient of the last value in a divided difference is the reciprocal product of its differences from the earlier nodes.

Uniformly in all choices, these divided differences agree up to $o_{\Pr}(1)$ with the divided differences of $F(a-b)$. Indeed on consecutive grid nodes this follows from (4) up to order $2q-2$ by the ordinary factorial formula for divided differences. The column differences have the opposite sign and a bounded index shift. On arbitrary grid nodes each divided difference is a convex combination of consecutive ones of the same order. To see it insert a missing interior node $t$ among nodes $t_0<\cdots<t_l$. The combination omitting the last and first nodes of the enlarged list with weights $(t-t_0)/(t_l-t_0)$ and $(t_l-t)/(t_l-t_0)$ equals the original difference, by the interpolation coefficients. Iterate on the shorter spans in each coordinate. For the smooth function all derivative bounds used here hold uniformly on compact intervals for bounded $G$.

The divided determinant for $F(a-b)$ has a positive lower bound on these compact sets when $|G|$ is bounded, independently of the node spacings. Remove the positive factors depending only on one coordinate, leaving $e^{ab}$. Shift both node lists into the positive half-line, which again costs only uniformly bounded positive row and column factors. By the exponential series and Cauchy–Binet the determinant of $e^{a_i b_j}$ is at least

~~~math
             \frac{\prod_{i\lt j}(a_j-a_i)(b_j-b_i)}
                            {\prod_{l=0}^{q-1}l!}.
~~~

Indeed the term with degrees $0,\ldots,q-1$ gives this expression. Every other term is nonnegative because the generalized Vandermonde determinants at increasing positive nodes and increasing integer exponents are positive. Such a determinant cannot vanish by Rolle's theorem applied inductively after dividing by the lowest power. Its sign is positive by letting the first node decrease to zero after this division and expanding by that row. Take limits of the truncated exponential series. This proves strict positivity simultaneously for all the stated minors, since the divided entries are uniformly bounded in probability.

For the polynomial assertion, substitute $z=-1+\lambda y$ and divide by $B(Y)\lambda^r$. Writing $t=\lambda j$ the result is

~~~math
       \sum_{l=0}^r\binom rl y^{r-l}\lambda^{-l}\Delta^l f(j)
           = F(t)\mathop{\mathrm{He}}_r(y+G-t)+o_{\Pr}(1)
~~~

coefficientwise and uniformly in $j$, by (4) and the identity
$F(t+w)/F(t)=\exp((G-t)w-w^2/2)$.
The probabilists' Hermite polynomial has simple real roots by orthogonality against the positive normal density. On bounded sets of $G,t$ the rescaled limits are a compact family with simple real roots and leading coefficients bounded away from zero. Uniformly small real perturbations therefore keep all roots simple, bounded and real, as is seen by bracketing each root. Undoing the change of variable gives negative roots with probability tending to one.

## Testing just the curvature at the sampled sum

For a shorter test put $m=\lfloor n/2048\rfloor$ and use counts $B$ on $x,x^2,\ldots,x^m$. Take $Y$ distributed as $B/2^m$. By the [three-count comparison](three-neighbouring-counts-of-ordinary-subsets.md), uniform exponential growth is equivalent to the existence of a fixed $\epsilon>0$ such that

~~~math
   \Pr\{B(Y-1)B(Y+1)\le (1-\epsilon) B(Y)^2\}\ge\epsilon
~~~

at every sufficiently large eligible input. The lower bound on this probability remains open. Under failure of growth one can choose inputs at every sufficiently large width where the curvature in (1) holds for these counts as well. Indeed use the suffix form of (4)–(5) with word length $m+1$, for which (2) still holds. The count on the suffix alone has log support per position $H+o(H)$ by rescaling and (3).
