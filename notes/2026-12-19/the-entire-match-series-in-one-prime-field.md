# The entire match series in one prime field

The [binomial test](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) permits choosing the length of the test before the prime. We remove that order of choices. One term of the sum is constant in time and is both explicit and necessary to remove. After removing it we can use **all lengths at the same prime**.

## A finite test for the infinite sum

Use $N_j(a),F_s(x),L(a),J(j)$ from the [integer test](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) with $J(0)=1$. Thus $p$ is an odd prime, $n$ is its bit length, and the multiplier $y$ has order at least $n$. Define

~~~math
             b=\frac{\sum_a L(a)}{pL(0)},\qquad
             J^\circ(j)=J(j)-b .
~~~

For integer $k\ge2$ let $T_k(j)=\Pr(2(R-k^2)^2\ge jk)$ with $R$ counting heads in $2k^2$ independent fair tosses. The target is zero for $j>2k^3$. Form

~~~math
          \boxed{\displaystyle
            D_k^\infty(p,y)=\sum_{j=1}^\infty |J^\circ(j)-T_k(j)| .}   \tag{1}
~~~

**Theorem.** This is a finite rational calculation. Under uniform exponential subset growth it is at least $c k$ for some $c>0$ for all sufficiently large $k$ and primes and all eligible $y$. Under failure of growth, for every sufficiently large $k$ there are arbitrarily large primes and eligible multipliers for which

~~~math
          D_k^\infty(p,y)\ll1,\qquad
                 b\le p^{-1}(\ln p)^{C_k}.                            \tag{2}
~~~

Here the discrepancy bound is absolute. The exponent $C_k$ can depend on $k$. In particular even the **uncentered** sum of absolute errors through $\lfloor p^{1-\varepsilon}\rfloor$ is bounded by an absolute constant at such examples for every fixed $\varepsilon>0$, with the prime sufficiently large depending on $k,\varepsilon$.

Thus it would suffice to prove that the limit inferior over primes of the minimum of (1) over eligible $y$ is unbounded as $k$ varies. No allowance for a tail beyond a chosen test length is required. This divergence remains open.

### Evaluating the tail

Let $P_i$ average the three translations by $0,y^i,-y^i$ with probabilities $1/2,1/4,1/4$. Let $\Pi$ average over the whole prime field. Put $`r=\mathop{\mathrm{ord}}_p(y)`$, $Q=P_0\cdots P_{r-1}$, and $U_j=P_0\cdots P_{j-1}$ with $U_0=I$. For $a\ne0$ the Fourier eigenvalues of $U_j$ are

~~~math
                  u_j(a)=\prod_{i\lt j}\cos^2(\pi a y^i/p).
~~~

In particular they are nonnegative, nonincreasing in $j$, and tend to zero. For $`G_{s,l}=\mathbf1_{\{x:F_s(x)\ge l\}}`$ with $l\ge1$, the [level decomposition](the-abel-average-of-integer-matches-and-the-one-third-power.md#finite-summation-and-the-two-directions-of-comparison) expresses $J(j)$ as the sum of $\langle G_{s,l},U_jG_{s,l}\rangle$ divided by $L(0)$. Replacing $U_j$ by $\Pi$ gives exactly $b$, since $`\sum_a L(a)=\sum_{s,l}|\mathop{\mathrm{supp}}G_{s,l}|^2`$. Thus $J^\circ$ is nonnegative and nonincreasing. For integer $m\ge0$,

~~~math
   \sum_{j\ge m}(U_j-\Pi)=
       (I-Q+\Pi)^{-1}\sum_{i=0}^{r-1}(U_{m+i}-\Pi).                  \tag{3}
~~~

This is the geometric series on the nonconstant characters, and both sides vanish on constants. The inverse exists by the strict contraction on each nonconstant character. Apply (3) at $m=2k^3+1$ in the level decomposition. All entries are rational, proving the finite calculation. Equivalently the sum of $J^\circ$ starting at zero is the right derivative at zero of $t\sum_{j\ge0}(1-t)^j J(j)$.

Under growth the [one-bit bound and monotonicity](an-integer-test-against-one-row-of-pascals-triangle.md#proof-of-the-dichotomy) bound $J^\circ(j)\le J(1)$ away from one for all $j\ge1$. The same first $\lfloor\delta k\rfloor$ comparisons in that argument give the asserted linear lower bound.

## Estimates for a lifted return

Suppose that growth fails. Fix a sufficiently large $k$, put $h=1/k$ and choose a reciprocal nontorsion unit $\beta$ of log measure $H=h+O(h^2)$ by the [selection by powers](a-square-root-test-for-matches-at-every-large-block-length.md#choosing-a-prescribed-scale-and-many-copies). For a positive integer $q$ let $\alpha^q=\beta$ with $[\mathbb Q(\alpha):\mathbb Q(\beta)]=q$. Suppose $\alpha$ reduces to $y$ modulo $p$. We first describe the needed properties of the reduction so that we can later allow $q$ to grow.

* The signed returns of length $\ell=n+1$ lift to the order $\mathbb Z[\alpha]$. At each cut equality between two partial readings, including comparison with a displacement given by a signed word on the first $n$ powers, lifts as well. It suffices that every integer polynomial of degree at most $n$ and coefficients of absolute value at most four that vanishes at $y$ also vanishes at $\alpha$.
* We have $q\le n$. Each class of positions modulo $q$ has length at least $l_0(\beta)$, taken sufficiently large that the log cost per digit of the binary difference return in base $\beta$ is at most $H+H^3$ at every such length. This is permitted by the [box count](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length).

For fixed $\beta$ and $q$ these conditions hold at all sufficiently large admitting primes. The first follows from the bound $\ell H+q\deg(\beta)\ln(4\ell)<\ln p$ for the log absolute norm of a nonzero evaluation. Here $H$ is also the log measure of $\alpha$ by irreducibility. Eligibility follows by testing the differences $X^i-1$.

### An absolute exponential bound through the bit length

In fact at every such lift, independently of the class lengths or the return cost, we have

~~~math
         \boxed{\displaystyle
             J(j)\le\left(\frac{1+\exp(-(e^{2H}-1)/8)}2\right)^j
                       \le e^{-c H j}\qquad(1\le j\le n)}             \tag{4}
~~~

with an absolute $c>0$ for small $H$. This bound works directly on the lifted word even without a decomposition into classes.

Take the [expanding coordinate](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) of $\alpha$, denoted here by $Z_+$. Write $A$ for its contraction, $b_+,c_+$ for the two columns, $\gamma=e^{-H}$ and $d_+=\gamma^{-2}-1$. For a state updated by a signed digit $\xi$, the coordinate obeys

~~~math
       z'=A^{-1}z+c_+\xi,\qquad AA^*=I-b_+b_+^*,\qquad
           A c_+=b_+,\qquad \|b_+\|^2=1-\gamma^2 .
~~~

At any fixed cut, for the partial state $X$ conditioned on the return with that position omitted,

~~~math
              \mathbb E e^{v^* Z_+(X)}\le e^{\|v\|^2/2}.              \tag{5}
~~~

Indeed, solving backwards from the return gives $Z_+(X)$ as a sum of future digits with columns $-A^i b_+$ starting at $i=0$. The sum of the outer products of the columns is at most the identity by telescoping. Apply the [exponential moment inequality (4)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-entropy-of-a-return-and-its-linear-forms) to the signed return with the digit omitted. The argument includes the endpoints.

Let $\lambda$ be this cut law. At any displacement $a$ in the order, insert opposite exponential weights on $\lambda(x)$ and $\lambda(x+a)$ in Cauchy–Schwarz to get

~~~math
     \sum_x\sqrt{\lambda(x)\lambda(x+a)}
                \le\exp\big((\|v\|^2-v^* Z_+(a))/2\big)
~~~

for every real $v$. Explicitly use $`e^{-v^*Z_+(x)}`$ and $`e^{v^*Z_+(x+a)}`$ respectively and apply (5). Take $v=Z_+(a)/2$. Thus the mass in common is at most $`\exp(-\|Z_+(a)\|^2/8)`$. All comparisons needed for $J(j)$ agree on the order and in the field by lifting.

It remains to average over the random displacement itself. Put $\theta=1/8$, $`w=b_+^*z`$. The increment of the squared norm is $\gamma^{-2}w^2+2\gamma^{-2}w\xi+d_+\xi^2$, by the coordinate identities. Consequently

~~~math
     \frac{\mathbb E[\exp(-\theta\|z'\|^2)\mid z]}{\exp(-\theta\|z\|^2)}
        =\frac12 e^{-\theta\gamma^{-2}w^2}
                     (1+e^{-\theta d_+}\cosh(2\theta\gamma^{-2}w))
        \le \frac{1+e^{-\theta d_+}}2 .                              \tag{6}
~~~

For $0\le a\le1$ use $(1+a\cosh(2x))/(1+a)\le\cosh^2 x\le e^{x^2}$ and $\theta\le\gamma^2$. Iterating from zero proves (4).

### A contraction beyond the original word

For every fixed $\beta$ as above there are constants $C_\beta,c_\beta>0$ such that at all sufficiently large admitting primes, independently of $q$,

~~~math
       \sum_{j\ge m} J^\circ(j)\le C_\beta q n J^\circ(m)
                               \qquad(m\ge0).                         \tag{7}
~~~

We include the elementary recurrence argument. Let $P$ be the fixed monic minimal polynomial of $\beta$, of degree $d$. Write $x=y^q$ and let $a$ be any nonzero frequency. There is a constant $\eta>0$ depending only on $P$ such that among the first $C_\beta n$ centered representatives $z_i$ of $a x^i$ there is one with $|z_i|\ge\eta p$. Otherwise taking $`\eta<1/\|P\|_1`$ makes every recurrence $\sum_{j=0}^d P_j z_{i+j}=0$ exact in the integers by reduction modulo $p$.

Write $V_i=(z_i,\ldots,z_{i+d-1})^t$ and let $A$ be the integer companion matrix taking $V_i$ to $V_{i+1}$. At an expanding root $\lambda$ take a nonzero left eigenvector $w$ with entries in $\mathbb Z[\lambda]$, possible by clearing denominators. We have $wV_0\ne0$. Otherwise the conjugate rows, which are independent since the roots are distinct, all kill the nonzero integer vector $V_0$. All other conjugates of this algebraic integer are $O_\beta(p)$, so $|wV_0|\gg_\beta p^{1-d}$. But $|wV_i|=|\lambda|^i|wV_0|\ll_\beta p$ forces $i\ll_\beta n$. This contradicts the assumed length for a sufficiently large constant.

Apply this observation to indices in steps of $q$ starting at any position of the frequency product. Every block of length $q\lceil C_\beta n\rceil$ contracts every nonzero character by a factor at most $\cos^2(\pi\eta)<1$, using $\eta<1/2$. The positive Fourier weights in (3) give (7) by summing over the blocks.

## Combining the estimates at one fixed prime

For fixed large $k$ put $m_0=2k^3$. Choose a prime $q$ as large as necessary **after** fixing $\beta$ and $k$, with $X^q-\beta$ irreducible over the base field as in the [prime extension construction](a-square-root-test-for-matches-at-every-large-block-length.md#choosing-a-prescribed-scale-and-many-copies). Require $m_0/q\le H^3/(m_0+1)$. Then take arbitrarily large admitting primes for the fixed extension. Through $m_0$ the [summable estimate](two-terms-of-the-abel-minimum-and-a-tauberian-bound-for-individual-lengths.md#one-prime-for-all-lengths-through-n) and [binomial comparison](an-integer-test-against-one-row-of-pascals-triangle.md#proof-of-the-dichotomy) give

~~~math
                    \sum_{j=1}^{m_0}|J(j)-T_k(j)|\ll1 .              \tag{8}
~~~

More generally this conclusion uses only the two lifting and length conditions above and $m_0/q\le H^3/(m_0+1)$, with $l_0(\beta)$ sufficiently large. In that proof the only comparisons needed are the lifted returns, the matches up to $m_0$, and shifts by the powers and their doubles. The error on exceptional cuts is $O(m_0^2/q)$ in the sum. The actual phase estimates at the two class lengths hold on the order whenever the cost bound holds. In particular the rate there is $1/k+O(k^{-2})$ uniformly in $q$ by the [comparison with the unit energy](two-terms-of-the-abel-minimum-and-a-tauberian-bound-for-individual-lengths.md#returning-to-the-price-at-one).

By (4) the remaining sum through $n$ is $O(H^{-1}e^{-c H m_0})$. The centered tail beyond $n$ costs at most $C_\beta qn e^{-cHn}$ by (4) and (7). The subtraction of $b$ through $m_0$ costs $o(1)$ since $b\le J(n)$ by (3) and (4). This proves the discrepancy assertion in (2).

To bound $b$ more accurately, each cut state on the order has all expanding coordinates bounded by constants depending only on $\alpha$ by solving backwards. Contracting coordinates are bounded by summing forwards, and every coordinate of modulus-one base is bounded by $\ell$. The order is a lattice in the embedding space, so there are at most $C_\alpha(1+\ell)^{\deg\alpha}$ possible states, by covering the box with unit boxes. From the formula for $b$ using level sets,

~~~math
                     b\le p^{-1}\max_s|\mathop{\mathrm{supp}} F_s|.
~~~

This gives (2) and proves the assertion for the uncentered profile.

### A consequence at zero Abel parameter

The binomial tails sum to $k+O(1)$. In particular at the same primes

~~~math
        \left.\frac{d}{dt}\left(t\sum_{j\ge0}(1-t)^j J(j)\right)
                                    \right|_{t=0+}=k+O(1)
~~~

with an absolute constant. The difference of the entire series $\sum_{j\ge1}J^\circ(j)z^j$ and the binomial polynomial $\sum_{j=1}^{2k^3}T_k(j)z^j$ is bounded by an absolute constant throughout the closed unit disk, by (1). The coefficient discrepancy controls all arguments at once.
