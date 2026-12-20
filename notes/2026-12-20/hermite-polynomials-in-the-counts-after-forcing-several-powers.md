# Hermite polynomials in the counts after forcing several powers

Force several slots of an ordered sum of powers to contribute $1$. At a random sum, the successive counts have a Gaussian limit after normalization. Their finite differences of every fixed order have limits given by Hermite polynomials. We prove convergence in mean of the **maximum** error over a growing interval of forced lengths. This implies simultaneous strict log concavity and real zeros for a family of polynomials formed from the integer counts.

## The finite counts

Let $\beta$ run through nontorsion algebraic units of degree $d$ with log Mahler measure $H$. Let $p$ be an odd $n$-bit prime and let $x$ be any root of the minimal polynomial of $\beta$ modulo $p$. Use positive integer lengths $k$ with

~~~math
           H\to0,\qquad k/(nH)\to\infty,\qquad
                            d\ln(6(n+k))=o(nH).
~~~

These conditions imply $nH\to\infty$. As in the [fixed density theorem](the-forced-power-distance-at-any-fixed-positive-density.md#the-finite-experiment), let $C_l(v)$ count the ordered lists of $l$ exponents from $[0,n)$ with powers of $x$ summing to $v$ modulo $p$. Allow repetitions and count the empty list at zero. Sample $V$ with law $C_k(v)/n^k$ and set

~~~math
          f_j=\frac{n^j C_{k-j}(V-j)}{C_k(V)}
                        \quad(0\le j\le k),\qquad
          \lambda=\sqrt{2nH/k}.
~~~

The numerator in $f_j$ fixes $j$ specified slots at exponent zero and compensates for the lost choices. Thus $f_j$ is the likelihood ratio against the ordinary sum and $\mathbb E f_j=1$. Indeed every forced reading is also an ordinary reading. Write $\Delta f_j=f_{j+1}-f_j$. The one-slot distance $E_k=\tfrac12\mathbb E|f_1-1|$ satisfies

~~~math
                  \lambda\sim\sqrt{2\pi}\,E_k\to0                      \tag{1}
~~~

by the fixed density theorem. In particular the numbers of forced slots considered below are $o(k)$ since $k\lambda\to\infty$.

Use the probabilists' Hermite polynomials, specified by

~~~math
        \exp(uy-u^2/2)=\sum_{r\ge0}\mathop{\mathrm{He}}_r(y)u^r/r!.
~~~

**Theorem.** There is a statistic $X_k$ of the ordinary sum, with $X_k\Rightarrow N(0,1)$, such that for every fixed $A>0$ and integer $r\ge0$,

~~~math
   \boxed{\displaystyle
    \mathbb E\max_{0\le j\le A/\lambda}
        \left|\lambda^{-r}\Delta^r f_j
             -e^{j\lambda X_k-(j\lambda)^2/2}
                         \mathop{\mathrm{He}}_r(X_k-j\lambda)\right|
                              \longrightarrow0 .}                     \tag{2}
~~~

All indices in maxima are integers. In particular $X_k=(f_1-1)/\lambda+o_{L^1}(1)$. In statements in probability one can use this last count statistic instead, and use $`\sqrt{2\pi}\,E_k`$ in place of $\lambda$, by tightness and continuity on compact sets.

For example, when $j\lambda\to u\ge0$ the total variation distance with $j$ slots forced tends to $2\Phi(u/2)-1$, where $\Phi$ is the standard normal distribution function. Indeed it is $\tfrac12\mathbb E|f_j-1|$. Use (2) at order zero and the exponential moment bounds proved below, then integrate the difference of the two normal densities.

## The real statistic on the fixed length

Begin on the additive group of $\mathbb Z[\beta]$. Let $\mu$ be the law of $\beta^I$ with $I$ uniform on $[0,n)$ and $`\mu_l=\mu^{*l}`$, with $\mu_0$ the point mass at zero. The [norm argument for fixed lengths](the-forced-power-distance-at-any-fixed-positive-density.md#recovering-a-single-integer-length) preserves all readings through length $k$ on reduction. In fact a nonzero difference has absolute norm at most $`(2k)^d e^{nH}=\exp(o(n))<p`$, whereas vanishing modulo $p$ would imply divisibility of the norm by $p$. In particular the first $n$ powers remain distinct, and every statistic of the native reading at these lengths can be used in the prime cycle.

We use the [linear functional and bounds (5)](the-forced-power-distance-at-any-fixed-positive-density.md#a-bounded-linear-statistic). Its value $v_i$ on $\beta^i$ is $b_i/a_0$, where $a_0=1-e^{-2H}$ and $b$ is the projection of $e_0$ in real $\ell^2(\mathbb N_0)$ onto the span of the real and imaginary parts of $(z^j)_{j\ge0}$ at contracting conjugates $z$. We have

~~~math
    v_0=1,\qquad |v_i|\le1,\qquad
    \sum_{i\ge0}v_i^2=1/a_0,\qquad
    \sum_{i\ge1}i v_i^2\le d/a_0^2.
~~~

Write $`B=\sum_{i<n}v_i^2`$, $`\bar v=n^{-1}\sum_{i<n}v_i`$, and $\sigma^2=B/n-\bar v^2$. The omitted squared norm is at most $d/(na_0^2)=o(1/H)$. Further, by Cauchy–Schwarz with weights $i+1$,

~~~math
       (n\bar v)^2\le(1+\ln n)(1/a_0+d/a_0^2)=o(n/H).
~~~

Consequently

~~~math
            B\sim1/(2H),\qquad \sigma^2\sim 1/(2nH),
                         \qquad \bar v=o(\sigma).                    \tag{3}
~~~

For independent uniform exponents $I_i$, put

~~~math
        Z_i=(v_{I_i}-\bar v)/\sigma,\qquad
        X_l=l^{-1/2}\sum_{i=1}^l Z_i,\qquad
        \lambda_l=\sqrt{2nH/l}.
~~~

At length $l$ the variable $X_l$ is a function of the sum by linearity. The $Z_i$ have mean zero, variance one and absolute value at most $2/\sigma$ eventually. Whenever $l/(nH)\to\infty$, $X_l$ converges to a standard normal with bounded exponential moments at every fixed real argument. Indeed for bounded real or imaginary $s$,

~~~math
  \mathbb E e^{s Z_1/\sqrt l}
      =1+\frac{s^2}{2l}
                   +O_s\left(\frac{1}{l^{3/2}\sigma}\right)
      =1+\frac{s^2}{2l}+o(1/l)
~~~

by the third moment bound $\mathbb E|Z_1|^3\le2/\sigma$. Raise this to the $`l`$th power. We use these bounds also for all sequences $l/k\to1$.

## A signed approximation at one integer length

Use $`\|\cdot\|_1`$ for the sum of absolute masses of a signed measure and let $\tau_1$ denote translation by one. We first show

~~~math
   \boxed{\displaystyle
    \|\,\tau_1\mu_{k-1}-\mu_k-\lambda X_k\mu_k\,\|_1=o(\lambda).}      \tag{4}
~~~

Knowing only the norm of the difference would not specify its sign at a given reading. For (4) use the [exponential tilt estimate](the-forced-power-distance-at-any-fixed-positive-density.md#the-full-translated-law-is-close-to-an-exponential-tilt) before taking the norm of the linear term.

More explicitly let $na=k-k^{3/4}$, take independent Poisson counts $N_i$ of mean $a$, and let $M$ be the law of the reading together with its total count. Let $Q$ be its translate by $(1,1)$. The hypotheses of that estimate hold since $a/H\to\infty$ and $na\sim k$. Its tilt has exponent

~~~math
         U=\frac{\sum_{i\lt n}v_i(N_i-a)}{aB}-\psi,\qquad
                 \psi=O(1/(aB)),\qquad \mathbb E_M e^U=1 .
~~~

The cited relative entropy calculation gives $`\|Q-e^U M\|_1=o((aB)^{-1/2})`$. Since $\mathbb E_M|e^U-1-U|=\psi$ and $(aB)^{-1/2}\sim\lambda$, it follows that

~~~math
        \left\|Q-M-\frac{\sum_{i\lt n}v_i(N_i-a)}{aB}M\right\|_1
                                                          =o(\lambda).
~~~

Let $p_l$ be the Poisson masses of mean $na$, using $p_{-1}=0$. In the slice with total count $l\ge1$, $Q$ gives $p_{l-1}\tau_1\mu_{l-1}$ and $M$ gives $p_l\mu_l$. Replacing $p_{l-1}$ by $p_l$ in these slices costs $O(k^{-1/2})=o(\lambda)$ after summation by unimodality and Stirling. The numerator of the linear term there is $`\sqrt l\,\sigma X_l+(l-na)\bar v`$. Dropping the last term costs at most

~~~math
              \frac{\sqrt{na}\,|\bar v|}{aB}=o(\lambda)
~~~

by (3). We therefore have

~~~math
        \sum_{l\ge1}p_l\left\|\tau_1\mu_{l-1}-\mu_l
                           -\frac{\sqrt l\,\sigma}{aB}X_l\mu_l
                     \right\|_1=o(\lambda).
~~~

The lengths $k-2k^{3/4}\le l\le k$ have probability tending to one. Select one such $l$ with error $o(\lambda)$. Convolve with $\mu_{k-l}$. For the linear term, exchangeability gives

~~~math
        (X_l\mu_l)*\mu_{k-l}=\sqrt{l/k}\,X_k\mu_k
~~~

since given the full sum the expected sum of the first $l$ centered observations is $l/k$ times the known total. The new coefficient is $`l\sigma/(\sqrt k\,aB)\sim\lambda`$ by (3). The error cannot increase on convolution, and $\mathbb E|X_k|\le1$. This proves (4). The argument applies at any lengths satisfying the theorem's assumptions.

## All fixed orders at zero

For fixed $r\ge1$ the measure with density $\Delta^r f_0$ relative to $\mu_k$ is exactly

~~~math
              (\delta_1-\mu)^{*r}*\mu_{k-r},                          \tag{5}
~~~

where $\delta_1$ is the point mass at one. Indeed expanding gives the alternating binomial sum of the translated laws. Each is supported on the support of $\mu_k$ because one is an allowed summand.

Partition the $k$ draws into $r$ blocks of lengths $l_i$ differing by at most one. The measure in (5) is the convolution of the $r$ first differences at these lengths. By (4) it differs in $\ell^1$ by $o(\lambda^r)$ from the convolution of the $\lambda_{l_i}X_{l_i}\mu_{l_i}$. To see this replace the factors successively, using the product bound for convolution norms. Each old and new factor has norm $O_r(\lambda)$ and each error is $o(\lambda)$.

Divide by $\lambda^r$. In the resulting density, condition on the full sum and average over a uniform permutation of the draws. Before conditioning, the normalized product of the linear terms is $k^{r/2}$ times the product of the $r$ block averages of the $Z_i$. One index chosen uniformly in each block gives a uniform ordered tuple of distinct indices after permutation. Thus the resulting density is the conditional expectation of

~~~math
       U_{k,r}=\frac{k^{r/2}}{(k)_r}
                \sum_{\substack{i_1,\ldots,i_r\le k
                                \\ \text{all distinct}}}
                         Z_{i_1}\cdots Z_{i_r},
             \qquad (k)_r=k(k-1)\cdots(k-r+1).
~~~

We have $`U_{k,r}-\mathop{\mathrm{He}}_r(X_k)\to0`$ in $L^1$. Indeed in the formal power series

~~~math
        \ln\prod_{i=1}^k(1+u Z_i/\sqrt k)
          =\sum_{s\ge1}\frac{(-1)^{s-1}u^s}{s}
                              k^{-s/2}\sum_i Z_i^s
~~~

the linear term is $uX_k$ and $k^{-1}\sum_i Z_i^2\to1$ in probability, since its variance is at most $4/(k\sigma^2)=o(1)$. For $s\ge3$ the absolute normalized power sum is bounded by $`(2/(\sqrt k\,\sigma))^{s-2}`$ times the normalized square sum. It tends to zero. Exponentiate through fixed degree $r$ using tightness of $X_k$. The coefficient at that degree times $r!$ is $`(k)_r U_{k,r}/k^r`$, giving the desired difference in probability. For uniform integrability, independence and centering give

~~~math
                 \mathbb E U_{k,r}^2=r!\,k^r/(k)_r,
~~~

since only equal sets of indices in the two tuples contribute. The statistic $X_k$ has bounded moments of every fixed order by the exponential moment bound. Conditioning now yields

~~~math
      \mathbb E\left|\lambda^{-r}\Delta^r f_0-
                             \mathop{\mathrm{He}}_r(X_k)\right|=o(1).    \tag{6}
~~~

For $r=0$ this holds identically.

## Uniform control over the forced lengths

Use $u_j=j\lambda$, $X=X_k$, and write

~~~math
       D_{r,j}=\lambda^{-r}\Delta^r f_j,\qquad
       G_r(u,y)=\partial_u^r e^{uy-u^2/2}
                       =e^{uy-u^2/2}\mathop{\mathrm{He}}_r(y-u).
~~~

First we put the maximum **outside** the expectation and prove

~~~math
   \max_{0\le j\le A/\lambda}
       \mathbb E|D_{r,j}-f_j\mathop{\mathrm{He}}_r(X-u_j)|=o(1).         \tag{7}
~~~

For each $j$ put $l=k-j$. As a measure relative to the original law, $\Delta^r f_j$ gives (5) at length $l$ translated by $j$. The same translate of $\mu_l$ has density $f_j$. Even where $f_j=0$ the signed measure vanishes, by the support inclusion for the remaining $r$ slots. Under the law weighted by $f_j$, the shorter statistic $X_l$ at $V-j$ is exactly

~~~math
            Y_j=\sqrt{k/l}\,X-\frac{j(1-\bar v)}{\sigma\sqrt l}.
~~~

This uses the native reading, which is unambiguous by the norm bound. Formula (6) at length $l$ implies

~~~math
       \mathbb E\left|D_{r,j}-
             f_j(\lambda_l/\lambda)^r\mathop{\mathrm{He}}_r(Y_j)\right|
                                                         =o(1)
~~~

uniformly, since $l/k\to1$ along every sequence of these $j$. By (3), $(1-\bar v)/(\sigma\sqrt k)\sim\lambda$, so $Y_j-(X-u_j)=o(1)(1+|X|)$ uniformly. Under $f_j$ the variable $X$ is a bounded multiple of $Y_j$ plus a bounded shift. In particular $\sup_j\mathbb E f_j(1+|X|)^s$ stays bounded for each fixed $s$, by the exponential moment estimate at length $l$. Since $\lambda_l/\lambda\to1$ uniformly, polynomial continuity with these moment bounds proves (7).

Let $e_j=f_j-G_0(u_j,X)$ and $R_j=D_{1,j}-f_j(X-u_j)$. On $|X|\le B_0$ the exact first difference and Taylor's formula yield

~~~math
       e_{j+1}=(1+\lambda(X-u_j))e_j+\lambda R_j
                                      +O_{A,B_0}(\lambda^2).
~~~

Here $e_0=0$. Iterating using $|1+\lambda(X-u_j)|\le1+\lambda(A+B_0)$ proves

~~~math
    \mathbb E\left[{\bf1}_{|X|\le B_0}\max_{j\le A/\lambda}|e_j|\right]
        \ll_{A,B_0}\lambda\sum_{j\le A/\lambda}\mathbb E|R_j|
                              +\lambda=o(1)
~~~

by (7). For each fixed $s$, the tail contribution to $\mathbb E(1+|X|)^s|e_j|$ is $O_{A,s}(1/B_0)$ uniformly in $j$ for $B_0\ge1$. Indeed $|e_j|\le f_j+e^{A|X|}$, and we have the weighted moment bounds above and bounded exponential moments under the original law. Taking $B_0$ large shows that the maximum of these weighted expectations tends to zero. Hence (7) gives

~~~math
            \max_{j\le A/\lambda}
                      \mathbb E|D_{r,j}-G_r(u_j,X)|=o(1)              \tag{8}
~~~

for every fixed order.

Finally $D_{r,j+1}-D_{r,j}=\lambda D_{r+1,j}$. Telescoping from zero and comparing with the derivative of $G_r$ bounds the expectation in (2) by

~~~math
 \begin{aligned}
    &\mathbb E|D_{r,0}-G_r(0,X)|
      +\lambda\sum_{j\le A/\lambda}\mathbb E|D_{r+1,j}-G_{r+1}(u_j,X)|
    \\ &\hspace{35mm}
      +O_A(\lambda)\mathbb E\sup_{0\le u\le A+1}|G_{r+2}(u,X)|.
 \end{aligned}
~~~

The first two terms tend to zero by (8), and the last expectation is bounded by the exponential moment estimate. This proves (2), including the maximum inside the expectation.

## Log concavity and Jensen polynomials

Write $a_j=C_{k-j}(V-j)$. For every fixed $A>0$, with probability tending to one all $a_j$ through $A/E_k+2$ are positive. Indeed, restrict $X_k$ to a fixed large compact interval. The order zero limit in (2) is uniformly bounded away from zero there, using (1) to enlarge the window by a constant factor. Then let the compact interval grow. We claim

~~~math
      \boxed{\displaystyle
         \max_{0\le j\le A/E_k}
         \left|\frac{1-a_j a_{j+2}/a_{j+1}^2}{2\pi E_k^2}-1\right|
                              \longrightarrow0
                  \quad\text{in probability}.}                      \tag{9}
~~~

Assign any value on the exceptional event of a zero denominator. The quotient $a_j a_{j+2}/a_{j+1}^2$ is unchanged on using $f$ instead. The identity

~~~math
        f_{j+1}^2-f_j f_{j+2}
              =(\Delta f_j)^2-f_j\Delta^2 f_j
~~~

gives (9) by (1)–(2), because $G_1^2-G_0G_2=G_0^2$ and $G_0(u+\lambda,X)/G_0(u,X)\to1$ uniformly on compact sets. In particular all the indicated inequalities $a_{j+1}^2>a_j a_{j+2}$ are strict simultaneously.

More generally fix an integer $r\ge1$ and form the reversed Jensen polynomial

~~~math
            J_{j,r}(z)=\sum_{l=0}^r\binom rl f_{j+l}z^{r-l}.
~~~

For $0\le j\le A/E_k$ substitute $z=-1+\lambda y$. The binomial theorem gives

~~~math
   \frac{J_{j,r}(-1+\lambda y)}{\lambda^r f_j}
     =\sum_{s=0}^r\binom rs y^{r-s}\frac{D_{s,j}}{f_j}
     =\mathop{\mathrm{He}}_r(y+X_k-j\lambda)+o_{\Pr}(1) .
~~~

The error tends to zero coefficientwise, uniformly in the indicated $j$, by (2) and the same compact restriction. The last equality uses the generating function for the Hermite polynomials. They have simple real roots. Indeed the generating function gives $`\mathop{\mathrm{He}}_0=1`$, $`\mathop{\mathrm{He}}_1(y)=y`$ and $`\mathop{\mathrm{He}}_{l+1}=y\mathop{\mathrm{He}}_l-l\mathop{\mathrm{He}}_{l-1}`$. At consecutive roots of $`\mathop{\mathrm{He}}_l`$ the values of $`\mathop{\mathrm{He}}_{l+1}`$ have alternating signs by induction, and monicity gives one further root beyond each extreme. This proves strict interlacing, starting with $`\mathop{\mathrm{He}}_2=y^2-1`$.

On the compact restriction the translates in the display range over a compact set of polynomials with distinct real roots. Simple real roots persist under sufficiently small real coefficient changes, by testing the signs on both sides of each root. Compactness makes the tolerance uniform. Thus **every** $J_{j,r}$ in the window has only simple real roots with probability tending to one. This is a property of the counts alone, since

~~~math
       J_{j,r}(z)=\frac{n^{j+r}}{C_k(V)}
                    \sum_{l=0}^r\binom rl a_{j+l}(z/n)^{r-l}.
~~~

For instance at $k=n$ a fixed positive probability of even one failure of strict log concavity in (9) at every sufficiently large eligible input with $E_n$ sufficiently small would imply a uniform growth gap. Indeed failure of growth supplies small units and [long prime reductions](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width) satisfying the hypotheses, for which (1) gives $E_n\to0$. The required lower bound on the probability of a failure is open.
