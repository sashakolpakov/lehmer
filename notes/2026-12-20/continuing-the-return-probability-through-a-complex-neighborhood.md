# Continuing the return probability through a complex neighborhood

At a real argument corresponding to a large fraction of occupied sites, the factors of the Fourier integral need not have a common sign. We bound the integral on complex disks by counting returns with the five digits $0,\pm1,\pm2$. The lower bound at one real argument then propagates along the interval. This extends the [Shannon entropy comparison](shannon-entropy-in-the-comparison-of-opposite-binary-words.md#a-larger-fraction-of-the-sample).

## A larger fraction of occupied sites

Use the [spaced samples and their two generating functions](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#the-two-generating-functions). Thus $K$ is a uniform $k$-set of positions in $[0,n)$ with gaps greater than $h$ on the line or circle, where $hk/n\le1-\delta$ for fixed $\delta>0$. Work at a nontorsion unit $\beta$ of degree $d$ with $H=\ln M(\beta)\to0$, $M=nH\to\infty$, $d\ln(6n)=o(M)$ and $M/k\to\rho>0$. A set $D$ is successful if the number $T(D)$ of signings of all its powers giving both sum zero and sign balance zero is positive. Include the empty signing. Write

~~~math
                F_K(z)=\sum_{D\subseteq K}T(D)z^{|D|}.
~~~

The conclusions also apply at the [long prime reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half) since the balanced signing equalities are preserved. All auxiliary digit estimates can be taken at the unit.

**Theorem.** Fix $1/2<r<1$, $z=r/(2(1-r))$. If

~~~math
                  \boxed{\displaystyle
                         \rho\le-\ln(1/4+r/2),}                       \tag{1}
~~~

then in probability,

~~~math
          \frac1k\ln F_K(z)\ \longrightarrow\ \ln(1+2z)-\rho .
                                                                         \tag{2}
~~~

The log number per site of successful $D\subseteq K$ with $\big||D|-rk\big|\le\eta k$ tends as the window shrinks to

~~~math
              \mathcal H(r)-(\rho-r\ln2)_+,\qquad
     \mathcal H(r)=-r\ln r-(1-r)\ln(1-r).                              \tag{3}
~~~

For any fixed tolerance the exception in (2) has probability at most $e^{-ck}$ with some $c>0$. The same holds in (3) for each sufficiently small fixed positive window, allowing $c$ to depend on the window and tolerance.

In particular let $b$ be the least integer for which $2^b$ bounds the number of ordinary binary sums at the prime. Under failure of uniform growth take the long reductions and $k$ nearest $b/r$, so $\rho=r\ln2$. The full rate $\mathcal H(r)$ in (3) holds up to the unique root

~~~math
        \boxed{\displaystyle 1/4+r_0/2=2^{-r_0},\qquad
                                  r_0=0.71684938\ldots .}             \tag{4}
~~~

The left side increases and the right side decreases. The stated digits follow by bracketing between $0.71684938$ and $0.71684939$, for example using the first twelve terms of the series for $`\ln u=2\mathop{\mathrm{artanh}}((u-1)/(u+1))`$ with the geometric tail bound for $u=2$ and $u=1/4+r/2$. By taking the spacing fraction arbitrarily close to one, the minimum gap of these successful sets can approach $r_0 n/b$ from below. The argument still allows unused sites of $K$.

## A return estimate for bounded digits

Fix a probability vector $(p_b)$ on a fixed finite set of integers including zero, with $0<p_0<1$. Given $K$, draw independent digits $b_i$ of that law. Write $U(K)$ for the probability of

~~~math
                 \sum_{i\in K} b_i\beta^i=0,\qquad
                 \sum_{i\in K} b_i=0 .
~~~

For each fixed $\epsilon>0$, except with probability at most $e^{-c k}$ over the choice of $K$,

~~~math
           \boxed{\displaystyle
                \frac1k\ln U(K)\le
                   \max(\ln p_0,-\rho)+\epsilon .}                   \tag{5}
~~~

Here is the modification of the [fractional moment argument (5)–(7)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#tilting-and-the-block). Let $\mathcal K$ be the family of allowed sets and $L_j$ the number of allowed $j$-sets. For $0<\theta<1$ give $K$ probability proportional to $U(K)^\theta$. On it draw the digits given return. Order the positions uniformly and let $W_0,W$ record just the positions and the full letters $(i,b_i)$ respectively. Then

~~~math
       \ln\left(k!\sum_{K\in\mathcal K} U(K)^\theta\right)
       =(1-\theta)\mathsf H(W_0)+\theta\mathsf H(W)
                           +\theta\mathbb E\sum_{i\in K}\ln p_{b_i}.
~~~

Indeed the conditional digit entropy is the mean of $\ln U(K)-\sum_i\ln p_{b_i}$. Since $p_0^k\le U(K)\le1$, the position entropy is at least $k\ln n-O(k)$.

Take a prefix of full letters, a short block and a suffix of length $j$, with $k-j$ an arbitrarily small fraction of $k$. Given the prefix $P$, mark letters of conditional next-letter mass at least $\alpha/n$, for fixed small $\alpha>0$. Write $I$ for the sites with a marked nonzero digit. The [block estimate (7)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#tilting-and-the-block) gives conditional mutual information of block and suffix given $P$ at least

~~~math
                            H\mathbb E|I|-\xi k
~~~

for arbitrarily small fixed $\xi>0$. Indeed the value of a letter is $b_i\beta^i$ and the total is zero. The word is exchangeable with a fixed alphabet and entropy at least $k\ln n-O(k)$, so the block sum entropy is $O(k)$ by the mutual information bound there. The [independent probe rank estimate (3)](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) applies to this scalar alphabet. The rank at a site is exactly its indicator of membership in $I$.

Pay for the prefix and block in the entropy identity using at most $(k-j)(\ln n+O(1))$ and drop their nonpositive log weights. Subtract $\theta$ times the mutual information bound for the full word. Given $P$ and the suffix positions the entropy of a marked digit plus its expected log weight is at most

~~~math
                          f_i=\mathbf1_{i\notin I}\ln p_0
~~~

at its site. This is the entropy bound by the log total allowed weight. By exchangeability the expected fraction of unmarked letters in the suffix is $O(\alpha)$. Giving their flags and paying the possible loss $|\ln p_0|$ on each such site costs $O(k\alpha\ln(1/\alpha))$ by concavity. The suffix position entropy has coefficient one. By the [weighted position count (4)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions), that entropy plus the expected sum of $\theta f_i$ on the suffix costs at most

~~~math
           \ln(j! L_j)+\theta\frac{j}{n}\mathbb E\sum_i f_i
                                  +O(\theta^2 k+\ln k).
~~~

Replacing $j$ by $k$ in the weight term costs at most $O(k-j)$, and $\ln(j! L_j)+(k-j)\ln n\le\ln(k!L_k)+O_\delta(k-j+1)$. Put $u=\mathbb E|I|/n$. The net weight and information term divided by $k$ is $\theta((1-u)\ln p_0-u M/k)$. Maximize over $0\le u\le1$ and let the prefix, block and cutoff errors tend to zero at fixed $\theta$, as in the [suffix calculation](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#charging-the-suffix). Thus

~~~math
          \limsup \frac1k\ln\mathbb E_{K\ {\rm uniform}} U(K)^\theta
                      \le\theta\max(\ln p_0,-\rho)+O(\theta^2),
~~~

with the quadratic error constant independent of $\theta$. Markov at a small fixed $\theta$ proves (5).

## A cosine bound on a complex disk

Let $\chi$ be a Haar character of the additive group generated by the powers and an independent integer balance coordinate. Put $c_i=\Re\chi(\beta^i,1)$. By character orthogonality,

~~~math
        A_K(w)=\mathbb E_\chi\prod_{i\in K}(1-w+w c_i)
           =\sum_{D\subseteq K} T(D)(w/2)^{|D|}(1-w)^{k-|D|}.
                                                                         \tag{6}
~~~

At a real center $u\in[1/2,1)$ choose $0<s<1-u$ and set

~~~math
 \begin{aligned}
       q_0&=1/4+u/2+s,\qquad q_1=1-u-s,\qquad q_2=(2u-1)/4,
       \\ Q(c)&=q_0+q_1 c+q_2(2c^2-1).
 \end{aligned}
~~~

These nonnegative coefficients sum to one. For $-1\le c\le1$ and $|w-u|\le s$ we have

~~~math
                       |1-w+wc|\le Q(c).                              \tag{7}
~~~

In fact at $s=0$ subtracting $1-u+uc$ from $Q(c)$ gives $(2u-1)(1-c)^2/2$. Adding $1-u+uc$ instead gives a function vanishing at $-1$ with derivative $1+(2u-1)c\ge0$. The extra term $s(1-c)$ pays for the complex perturbation.

The integral of $\prod_{i\in K} Q(c_i)$ is the return probability for mass $q_0$ at zero, $q_1/2$ at each of $\pm1$ and $q_2/2$ at each of $\pm2$. Therefore if $\rho<-\ln(1/4+r/2)$, take a common sufficiently small $s$ with $1/4+r/2+s<e^{-\rho}$. Cover $[1/2,r]$ by finitely many disks of radius $s/2$ with centers on the segment. Apply (5) at all centers and use (7). For every $\epsilon>0$ outside an event of exponentially small probability,

~~~math
       \sup_{\mathop{\mathrm{dist}}(w,[1/2,r])\le s/2}|A_K(w)|
                              \le e^{-M+\epsilon k}.                  \tag{8}
~~~

There is no loss from a supremum inside an individual disk since the majorant there is independent of $w$.

## Propagating the lower bound

At $w=1/2$ the integral is the collision probability of independent fair binary words with the sum and size recorded. The [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) bounds the number of possible outputs by $e^{M+o(k)}$, so $A_K(1/2)\ge e^{-M-o(k)}$ for every $K$.

Fix $\eta>0$. If $A_K(r)<e^{-M-\eta k}$, then on $|w-r|\le b$ with $b>0$ sufficiently small in terms of $r,\eta,s$, (6) gives

~~~math
          |A_K(w)|\le
          (1+b/\min(r,1-r))^k A_K(r)\le e^{-M-\eta k/2}.
~~~

Choose $4b\le s/2$. Use a chain of $N$ steps of length at most $b$ from $r$ to $1/2$ along the segment, with $N$ fixed. At each point apply the three-circles inequality on radii $b,2b,4b$ to $e^M A_K(w)$. The middle maximum is at most the geometric mean of the inner and outer maxima. This follows also by comparing the log modulus on the annulus to the harmonic function affine in the log radius with the two boundary log maxima. The disk of radius $b$ at the next point lies in the middle disk. With (8), after $N$ steps we obtain

~~~math
         k^{-1}\ln(e^M A_K(1/2))
                          \le -2^{-N}\eta/2+(1-2^{-N})\epsilon .
~~~

Choosing $\epsilon<2^{-N}\eta/4$ contradicts the bound at $1/2$ for all large inputs. Thus (8) proves both sides of (2) in the strict range, since $A_K(r)=(1-r)^k F_K(z)$.

At equality in (1), approximate $r$ from below and use monotonicity of $F_K$ for the lower bound. For the upper bound use (5) with digits $0,\pm1$ of masses $1-r,r/2,r/2$, since $1-r\le1/4+r/2$.

For (3), throughout (1) $\ln(1+2z)>\rho$. Apply the [fractional moment estimate (5)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#a-fractional-moment-on-the-same-sample) at the fixed argument $z$ and at $ze^{\pm t}$ for small fixed $t>0$. The [two-sided tilt and Hölder argument](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#recovering-the-coefficients-without-multiplicities) now gives (3). It only needs the lower bound at $z$, since the two neighboring arguments are used for upper bounds. All disk radii, centers, error tolerances and window parameters can be fixed before taking the limit in $k$.

## A restriction on this method

For any finite normalized nonnegative cosine coefficients $q_j$ majorizing $|1-r+r\cos t|$ by $\sum_j q_j\cos(jt)$ for all $t$, testing $t=\pi$ shows the odd mass $o$ is at most $1-r$. At zero both functions have value one, so the second derivatives give $\sum_j j^2q_j\le r$. But this sum is at least $o+4(1-q_0-o)$. Thus $q_0\ge1/4+r/2$, attained by (7) at zero radius. This is a restriction on the single-site majorant. It does not preclude further extension of the coefficient law by a different argument.
