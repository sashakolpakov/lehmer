# Theta values and orders along dissociated targets of the original binary word

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$ and $`u_i=x^i`$ in $`\mathbb F_p`$, $`0\le i<n`$, for $`x\ne0`$. Write $`Y`$ for the number of distinct ordinary subset sums of the $`u_i`$. For $`t\in\mathbb F_p`$ put

~~~math
 \Theta_t(q)=\sum_{v\in\mathbb Z^n:\,\sum_i v_i u_i=t}q^{\|v\|_2^2},
 \qquad \lambda(t)=\min_{v:\,\sum_i v_i u_i=t}\|v\|_2^2,
 \qquad \rho_t=\frac{\Theta_t(e^{-\pi/3})}{\Theta_0(e^{-\pi/3})}.
~~~

The minimum is the least Fourier index with nonzero coefficient, including index zero for the relation lattice. With $`q=e^{2\pi iz}`$ these are components of the weight-$`n/2`$ theta form of the even relation lattice, with squared norm as quadratic form. Indeed its bilinear form is twice the dot product, so each integral representative belongs to its dual. After adjoining one free square to both series in odd rank, the even-rank Weil representation factors through a congruence quotient. Thus the ratios are modular functions on a common congruence subgroup, and the displayed real values are taken at the single imaginary quadratic point $`z=i/6`$. [Theta series of lattice cosets, Proposition 2.4](https://link.springer.com/article/10.1007/s00029-025-01110-0) · [Congruence quotient of the Weil representation](https://www.mathematik.tu-darmstadt.de/media/algebra/homepages/bruinier/publikationen/weil5.pdf#page=5) · [Centered value at the same point](the-centered-theta-value-of-the-original-relation-lattice-and-binary-collisions.md#a-single-algebraic-value-and-its-dual-lattice-sum)

Let $`D`$ be any set of targets whose subset sums are all distinct in the prime field. Set $`I(v)=((1+v)\ln(1+v)+(1-v)\ln(1-v))/2`$ for $`0\le v\le1`$, with $`0\ln0=0`$. Then

~~~math
 \sum_{t\in D} I(\rho_t)\le\ln Y,
 \qquad |D|\ln 2\le k\ln Y+32\,4^{-k}\sum_{t\in D}\lambda(t)
 \quad(k=1,2,\ldots).                                               \tag{1}
~~~

For example take any $`a\ne0`$ and any subset of $`a,2a,\ldots,2^{n-2}a`$. Its subset sums are distinct since $`2^{n-1}<p`$. A fixed positive fraction of these targets with $`\rho_t\ge\eta>0`$ gives a positive exponential growth rate for the ordinary word. A fixed positive fraction with bounded average first Fourier index does too. Both statements hold at every prime, even when the representations of the different targets overlap in every input position.

## Values at the imaginary quadratic point

Write $`q_0=e^{-\pi/3}`$, $`Z_0=\sum_{j\in\mathbb Z}q_0^{j^2}`$ and $`\nu(t)=\Theta_t(q_0)/Z_0^n`$. This is the endpoint law of independent centered Gaussian integer digits. Its Fourier transform is nonnegative by the Jacobi product at each site. Also $`\nu(0)\ge 1/Y`$. In fact the one-site transform at angle $`2\pi s`$ is $`\prod_{m\ge1}(1-\ell_m\sin^2(\pi s))`$ with $`\ell_m=4q_0^{2m-1}/(1+q_0^{2m-1})^2`$ and $`\sum\ell_m<1`$. Concavity of the logarithm bounds this transform below by $`\cos^2(\pi s)`$. Taking products and averaging bounds $`\nu(0)`$ below by the fair binary collision probability, which is at least $`1/Y`$. [Proof of the nome bound](the-centered-theta-value-of-the-original-relation-lattice-and-binary-collisions.md#a-single-algebraic-value-and-its-dual-lattice-sum) · [Jacobi product](https://dlmf.nist.gov/20.5.E3)

Let $`U`$ be uniform measure on the characters, and let $`\omega`$ have density $`\widehat\nu/\nu(0)`$ with respect to $`U`$. This is a probability density bounded by $`1/\nu(0)`$. Its relative entropy satisfies $`D(\omega\Vert U)\le\ln(1/\nu(0))`$. Fourier inversion gives $`\rho_t=\mathbb E_\omega\Re\chi(t)`$, in particular $`0<\rho_t\le1`$. For real $`w_t`$ the chord bound $`e^{wy}\le\cosh w+y\sinh w`$ for $`-1\le y\le1`$ gives

~~~math
 \mathbb E_U \exp\Big(\sum_{t\in D}w_t\Re\chi(t)\Big)
 \le \prod_{t\in D}\cosh w_t .
~~~

Every nonconstant term of the expanded product of chords averages to zero by character orthogonality and the distinct subset sums on $`D`$. The entropy inequality $`\mathbb E_\omega F-\ln\mathbb E_U e^F\le D(\omega\Vert U)`$ follows by Jensen's inequality. Apply it to the indicated linear combination and maximize $`w_t\rho_t-\ln\cosh w_t`$ separately at each target. The supremum is $`I(\rho_t)`$, giving the first assertion of (1).

This test with freely chosen targets also detects every list of exponential support. Indeed $`\rho_t\ge q_0^{\lambda(t)}`$ by translating the zero coset by a shortest representative and pairing $`v`$ with $`-v`$ in the sum. In particular each original nonzero generator has $`\rho_{u_i}\ge q_0`$. If $`\ln Y\ge cn`$, the original list contains at least $`c'(c)n`$ sites with distinct subset sums. This follows by taking the first binary representative for every endpoint in lexicographic order. A shattered set of sites for those representatives must have distinct subset sums, since replacing a larger partial representative by a smaller one would contradict the choice. The Sauer–Shelah bound now proves the assertion. Thus the maximum of $`\sum_{t\in D}I(\rho_t)`$ over dissociated targets grows linearly exactly when $`\ln Y`$ does. Restricting $`D`$ to a prescribed doubling progression gives the sufficient condition above. [Support and dissociation](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

## First Fourier indices and integer carries

For each $`t\in D`$ choose a shortest integer representative $`(a_{it})_i`$. Let $`\epsilon_t`$ be independent fair bits. The joint sum of their targets has entropy $`|D|\ln2`$. Its digit at site $`i`$ is $`V_i=\sum_{t\in D}a_{it}\epsilon_t`$. Write $`K=2^k`$, $`m_i=\mathbb E V_i`$, and $`Q_i=\lfloor(V_i-m_i)/K+1/2\rfloor`$. Then $`V_i-KQ_i`$ lies in the fixed interval $`[m_i-K/2,m_i+K/2)`$ of $`K`$ consecutive integers. After a constant translation the remainder endpoint is a sum of $`k`$ binary layers. Each layer has at most $`Y`$ possible values. Subadditivity of entropy gives

~~~math
          |D|\ln2\le k\ln Y+\sum_i H(Q_i).
~~~

Set $`s_i=K^{-2}\sum_t a_{it}^2`$. For $`s=s_i>0`$, Hoeffding's inequality gives $`\Pr(|Q_i|\ge j)\le2\exp(-2(j-1/2)^2/s)`$ for integers $`j\ge1`$. For $`s\le1/16`$, summing this bound gives $`\mathbb E|Q_i|\le4e^{-1/(2s)}\le4s^2`$. Compare the integer law of $`Q_i`$ by relative entropy with mass proportional to $`e^{-b|h|}`$ at $`h\in\mathbb Z`$. For $`b=\ln(1+1/s)`$ this gives $`H(Q_i)\le\ln(1+2s)+4s^2\ln(1+1/s)\le6s`$. For $`s\ge1/16`$ take $`b=1`$ and use $`\mathbb E|Q_i|\le1/2+\sqrt{s}/2`$, which follows from the variance of $`V_i`$. Then $`H(Q_i)\le\ln((e+1)/(e-1))+1/2+\sqrt s/2\le32s`$. A zero row is deterministic. Summing and using $`\sum_{i,t}a_{it}^2=\sum_{t\in D}\lambda(t)`$ proves (1).

For $`r=|D|`$ and $`v=r\ln2/\ln Y\ge2`$, take $`k=\lfloor v\rfloor-1`$. Rearranging the second bound in (1) gives

~~~math
             \sum_{t\in D}\lambda(t)\ge \frac{\ln Y}{512}\,4^{r\ln2/\ln Y}.       \tag{2}
~~~

In particular, at a hypothetical sequence with $`g=(\ln Y)/n\to0`$, every set of at least $`\delta n`$ targets in any one of the doubling progressions above has average first index at least $`(g/512)4^{\delta\ln2/g}`$ for every fixed $`\delta>0`$. A degree- and prime-uniform arithmetic estimate forcing enough small indices, or enough large theta ratios, on such a progression would prove exponential growth for the multipliers covered by it. The two inequalities themselves do not supply that estimate.
