# Approximating growing powers modulo one by bounded Fourier sums

Suppose $\beta$ is a Salem number tending to one, $H=\ln\beta$ and $d=\deg\beta$. Take a width $n$ with $d\ln(6n)=o(nH)$. Write $`\|u\|_{\mathbb R/\mathbb Z}`$ for the distance to an integer. For any fixed $B,\epsilon>0$ we have

~~~math
 \boxed{\displaystyle
 H\sum_{j=1}^{n-1}\left\|\theta\beta^j-
                \Re\sum_\ell c_\ell e^{2\pi i j t_\ell}
              \right\|_{\mathbb R/\mathbb Z}^2\longrightarrow\infty}
                                                                       \tag{1}
~~~

uniformly for real $\theta$ with $|\theta|\le B$ and $`\|\theta\|_{\mathbb R/\mathbb Z}\ge\epsilon`$, real frequencies $t_\ell$ and complex coefficients with $\sum_\ell|c_\ell|\le B$. All parameters and the number of terms may vary with the input. Equivalently one can use real parts of Fourier coefficients of arbitrary complex measures of total variation at most $B$.

The assertion includes approximation with errors and requires control only on a finite interval. For example, bounded total variation cannot account for all but $O(1/H)$ of these values exactly modulo one. A construction with bounded left side and bounded variation on some such length for every candidate near one would imply a Salem gap. We do not have that construction.

More generally use a sequence of nontorsion algebraic units with $H$ their log Mahler measure tending to zero. If $z$ is any conjugate with $\ln|z|\ge cH$ for a fixed $c>0$, replace $\theta\beta^j$ by $\Re(\theta z^j)$ in (1), allowing complex $\theta$ with $|\theta|\le B$ and $`\|\Re\theta\|_{\mathbb R/\mathbb Z}\ge\epsilon`$. The same proof works. No conclusion about the existence of a conjugate with this property is needed or implied.

## Allowing an upper triangular term in the squared row test

We combine the [estimate for squared row lengths](the-squared-mass-of-cyclic-phases-on-a-sparse-sample.md#a-test-using-differences-of-exponents) with the [description of triangular errors](triangular-phase-matrices-and-the-neutral-conjugates-of-a-salem-number.md#describing-the-triangular-error). At a unit $\beta$ as above use $k\sim 2nH/\ln2$ and take a uniform $k$-set $K$ of positions in $[0,n)$. No gap constraint is needed here. The same proof allows either fixed spacing fraction below one. Consider a fixed real array

~~~math
          E_{st}=R_{st}+\mathbf1_{t>s}\langle w_s,u_t\rangle
~~~

where the real Hilbert vectors have norms at most a constant $L\ge1$. Assume that for every balanced signed return $Z$ at the unit, supported inside $[0,n)$ with entries $0,\pm1$, the vector $EZ$ is integral. A balanced return means $\sum Z_t=\sum Z_t\beta^t=0$.

For fixed $C,\epsilon,\gamma>0$, the probability that at least $\gamma k$ sites $s\in K$ satisfy both

~~~math
           \|R_{ss}\|_{\mathbb R/\mathbb Z}\ge\epsilon,\qquad
                            \sum_{t\in K}R_{st}^2\le C               \tag{2}
~~~

is exponentially small in $k$.

Suppose instead that the event has probability $e^{-o(k)}$ on a subsequence. Use [the entropy comparison (5)](the-squared-mass-of-cyclic-phases-on-a-sparse-sample.md#after-erasing-a-few-sites-the-digits-have-nearly-full-entropy) to choose a family of such samples, a random signed return $Z$ on each sample and a uniform retained subset with conditional digit divergence $o(k)$ from the product law $\mu=(1/2,1/4,1/4)$ on $0,1,-1$. The [underlying count at the unit](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#the-two-generating-functions) applies with $nH/k\to(\ln2)/2$, and all the entropy estimates there apply for zero spacing. For this proof retain the sites independently with probability $r=1-\xi$ for a small fixed $\xi>0$. The same $o(k)$ divergence holds given the retained set $J$. Indeed the Bernoulli size exceeds the earlier $k-o(k)$ size only with exponentially small probability, and subsampling to any smaller uniform size does not increase divergence by data processing. At any size the divergence is at most $k\ln4$.

Keep the rows $s\in J$ satisfying (2) with $J$ in place of $K$. With probability tending to one there are at least $\gamma k/2$ of them if $\xi$ is small. Put $I_t=\mathbf1_{t\in J}$. Conditional on $K,Z$, for each retained row,

~~~math
   \sum_{t\in J}E_{st}Z_t
      =r(EZ)_s+\sum_{t\in K}R_{st}(I_t-r)Z_t+\langle w_s,M_s\rangle,
       \qquad M_s=\sum_{t\in K,\ t>s}(I_t-r)Z_t u_t .              \tag{3}
~~~

On the kept rows for which the original squared row cost is at most $2C$ the middle errors have expected sum of squares at most $2C\xi k$ in total, by first summing over those rows without testing retention. The expected number of kept rows of original cost greater than $2C$ is at most $2\xi k$, since retention then requires erasing at least half the squared mass. On these rows take the error modulo $r$ at cost at most $1/4$ in squared distance to $r\mathbb Z$.

Given $J$, the triangular term in (3) can be approximated on all retained rows to accuracy $\lambda$ by a vector on a list of length at most $\exp(O(\tau\ln(1/\tau))k)$, except with probability at most $4L^4\xi/(\tau\lambda^2)$ for any small fixed $\tau,\lambda>0$ and $\xi\le\lambda/(8L^2)$. This is exactly [the update rule and bounds (3)–(4)](triangular-phase-matrices-and-the-neutral-conjugates-of-a-salem-number.md#describing-the-triangular-error). Its proof only uses $|Z_t|\le1$ since a zero gives a zero increment. The list can be formed without knowing the erased sites or the digits.

For independent reference digits on $J$ and any fixed target, the chance that the left side of (3) on the kept rows lies within $\eta\sqrt k$ of this target modulo $r\mathbb Z$ in Euclidean distance is at most $e^{-c_0 k}$ when at least $\gamma k/2$ rows are kept. Here $\eta,c_0>0$ may be fixed independently of $\xi$ sufficiently small. To see this divide by $r$, so the residual row bounds become $4C$ and the diagonal distances are at least $\epsilon/2$ since $|R_{ss}|\le\sqrt C$ there. Condition on digits outside the kept rows. In the [proof of the finite matrix estimate (3)](the-squared-mass-of-cyclic-phases-on-a-sparse-sample.md#a-finite-estimate-for-a-matrix-with-a-visible-diagonal), choose the small principal submatrix and cover just the off-diagonal contribution of $R/r$. For every centre of this cover, expose the remaining independent digits in decreasing order. At each step the strict upper triangular term on the selected submatrix is now known. The conditional probability of passing the diagonal test is still at most $1/2$. The same binomial tail bound follows by successive conditioning, and the cover costs the same as before.

Take $\lambda<\eta/2$, then $\tau$ small enough to make the log list size at most $c_0 k/2$, then $\xi$ sufficiently small. By (3), the two expected error bounds and Markov, with probability at least $1/2$ the actual digits meet this distance test for a listed target with at least $\gamma k/2$ kept rows. Under the independent reference given $J$ the probability is at most $e^{-c_0 k/2}$ by the union bound. This contradicts the conditional divergence $o(k)$ and proves the assertion for (2).

## Applying the test to the powers

Suppose the left side of (1) stays bounded on a subsequence, in the more general formulation with conjugate $z$. Let $f(j)$ be the real part of the proposed Fourier coefficient. Use the fixed residual array

~~~math
 R_{st}=\begin{cases}
       \Re(\theta z^{t-s}) & t\le s,
       \\ \text{centred representative of }
                      \Re(\theta z^{t-s})-f(t-s)\pmod1 & t>s .
         \end{cases}
~~~

On the strict upper triangle put $\langle w_s,u_t\rangle=f(t-s)$. This factorization has both squared norms at most $B$, by using square roots of the coefficient moduli in each vector and separating the exponentials at $s$ and $t$. For a measure use the corresponding functions in the space of square-integrable functions against its variation measure, putting the complex density of modulus one in one factor. Take the real part of the Hilbert inner product.

The entire array $E$ is congruent entrywise to $\Re(\theta z^{t-s})$ modulo one. Since a signed relation at the unit holds at every conjugate, $EZ$ is integral for every return. The diagonal distances are at least $\epsilon$. Each row of $R$ has squared sum on the entire interval at most a constant times $1/H$. Indeed the lower triangle costs at most $B^2/(1-e^{-2cH})$, and the upper triangle uses the assumed bound on (1).

Conditional on any fixed $s$ belonging to the uniform $K$, the mean sampled row cost is at most

~~~math
                      B^2+\frac{k-1}{n-1}O(1/H)=O(1).
~~~

Thus a fixed $C$ can be chosen so the expected number of sampled rows of cost greater than $C$ is at most $k/4$. With probability at least half, at least $k/2$ rows satisfy (2). This contradicts its exponential estimate and proves (1).

For example at a Salem number an element $\alpha$ of the codifferent of $\mathbb Z[\beta]$ gives integral traces of $\alpha\beta^j$. In (1) take $\theta=\alpha_+$ at the expanding embedding and the negatives of the neutral terms for the Fourier sum. The only remaining term modulo one is the contracting term $-\alpha_-\beta^{-j}$. If the real embeddings and the neutral sum of absolute values were bounded, with expanding entry separated from the integers, the left side would be bounded by a geometric series. This recovers the [codifferent obstruction](triangular-phase-matrices-and-the-neutral-conjugates-of-a-salem-number.md#the-real-and-neutral-components-at-a-salem-number). Estimate (1) also permits arbitrary frequencies unrelated to the conjugates and arbitrary errors of bounded total squared mass on the scale $1/H$.
