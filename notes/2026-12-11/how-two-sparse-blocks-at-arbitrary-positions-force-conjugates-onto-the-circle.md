# How two sparse blocks at arbitrary positions force conjugates onto the circle

Fix $`s\ge2,C\ge1`$. Let $`U,V`$ be nonzero integer polynomials of degrees at most $`D\ge1`$, each with at most $`s`$ terms and coefficients bounded in modulus by $`C`$. Suppose their autocorrelations agree identically,

```math
                 U(T)U(1/T)=V(T)V(1/T).
```

Let $`\beta`$ be a nontorsion algebraic unit satisfying $`U(\beta)=-\beta^b V(\beta)`$, with $`U(\beta)V(\beta)\ne0`$ and integer $`b>D`$. Write $`\rho(\beta)`$ for the fraction of its conjugates off the unit circle. Then

```math
       \rho(\beta)\ll_{s,C}
          \min\left\{1,\left(\frac D{b-D}\right)^{1/[100(s+1)^2]}\right\}.     \tag{1}
```

The locations within both blocks can vary independently. In particular (1) holds for every factor of a reflected pair $`U(T)\pm T^b U^*(T)`$ which does not divide the seed. Earlier work gives additional information on the distribution of the Mahler mass for the special case of signed trinomials. [Reciprocal trinomial pairs](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-mass-of-each-factor-in-reciprocal-trinomial-pairs.md).

For a reciprocal unit $`\beta`$ annihilating two separated blocks with no autocorrelation assumption, there is an alternative directly at $`\beta`$. Either (1) holds, or $`\beta`$ already annihilates a nonzero integer relation with exponent span at most $`2D`$, at most $`2s^2`$ terms, and coefficients bounded by $`2sC^2`$. Indeed conjugating to $`\beta^{-1}`$ gives the vanishing of $`UU^\iota-VV^\iota`$. If this is not identically zero it is the shorter relation after a Laurent shift. If one block itself vanishes it supplies the shorter relation directly. This alternative does not require the word itself to be reciprocal.

## Measuring the seed at the angles of the conjugates

Put $`\delta=D/(b-D)`$ and assume it is small. The projective height of $`(U(\beta):V(\beta))`$ is $`b h_{\rm abs}(\beta)`$, since the two entries are nonzero with quotient $`-\beta^b`$. The coefficient lengths bound its archimedean contribution by $`D h_{\rm abs}(\beta)+\ln(Cs)`$, and its nonarchimedean local maxima are at most one by integrality. Thus $`D h_{\rm abs}(\beta)\le\delta\ln(Cs)`$.

A nontorsion algebraic unit $`\gamma`$ of small absolute height $`u`$ has first angular Fourier coefficient $`O(u^{1/5})`$, uniformly in its degree $`d`$. For a short proof put $`c_j=\exp(-|\ln|z_j||+i\arg z_j)`$ for all its conjugates. Folding the integral discriminant on the unit circle gives

```math
        \frac1{d^2}\left|\sum_j c_j\right|^2
                       \ll\frac{\ln(2d)}d+u .
```

This follows from the explicit logarithmic-kernel bound before equation (A) in the linked proof, retaining its $`2(d-1)\ln M(\gamma)`$ term. The mean difference between $`c_j`$ and the angular phases is at most $`2u`$. Dimitrov's house estimate gives $`u\gg d^{-2}`$, hence $`\ln(2d)/d\ll u^{2/5}`$ for small $`u`$. This proves the claimed angular bound. [Folded discriminant estimate](bounded-mahler-polynomial-count-for-the-prime-stride-proof.md#fold-the-roots-outside-a-variable-circle) · [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545).

Write $`U(T)=\sum_{j=1}^r c_j T^{e_j}`$ with distinct exponents, $`r\le s`$. A monomial seed has constant nonzero angular modulus and the sublevel estimate below is empty for small cutoffs. For $`r\ge2`$, let $`\mu`$ be the empirical distribution of $`(e^{ie_1\theta},\ldots,e^{ie_r\theta})`$ at the conjugate angles of $`\beta`$. Let $`\nu`$ be the distribution of this same vector at a uniform circle angle. For every frequency vector of max norm at most $`K`$, put $`q=\sum_j m_j e_j`$. For $`q=0`$ the Fourier coefficients of $`\mu,\nu`$ agree. For $`q\ne0`$ the second coefficient is zero and the first is the first angular coefficient of the unit $`\beta^q`$, with its conjugates counted equally often via the embeddings of $`\beta`$. Its absolute height is at most $`rKD h_{\rm abs}(\beta)\ll_{s,C}K\delta`$. For $`K\delta`$ small, the Fourier coefficient difference is consequently $`O_{s,C}((K\delta)^{1/5})`$, uniformly in all the exponent relations.

For $`0<\eta<1`$, choose a function $`\psi`$ on the $`r`$-torus equal to one for $`|\sum c_jZ_j|\le\eta`$, zero for $`|\sum c_jZ_j|\ge2\eta`$, and between zero and one elsewhere, by linear interpolation in the modulus. Its Lipschitz constant is $`O_{s,C}(1/\eta)`$. Convolution with the product of $`r`$ ordinary Fejér kernels of degree $`K`$ gives a trigonometric polynomial $`\psi_K`$ with uniform error $`O_{s,C}(\ln(2K)/(\eta K))`$. Indeed the kernels have mass one and first absolute angular moment $`O(\ln(2K)/K)`$ by their pointwise bound $`O(\min(K,1/(K\theta^2)))`$. Each Fourier coefficient of $`\psi_K`$ has modulus at most one, and there are $`O_s(K^s)`$ of them.

Under $`\nu`$, the event $`|\sum c_j Z_j|\le2\eta`$ has mass $`O_s(\eta^{1/(s-1)})`$. Apply the Turán–Nazarov inequality for an exponential sum on $`[0,2\pi]`$ and any measurable subset. The supremum on the full interval is at least one because a nonzero integral Fourier coefficient has modulus at least one. The cost of restricting to a set of relative measure $`m`$ is at most $`(C_0/m)^{r-1}`$, independently of the integer frequencies. Consequently

```math
 \mu\{|U(e^{i\theta})|\le\eta\}\ll_{s,C}
       \eta^{1/(s-1)}+\frac{\ln(2K)}{\eta K}
                             +K^s(K\delta)^{1/5}.                        \tag{2}
```

Here the event on the left means the value of the coefficient-linear form at the sampled tuple. [Nazarov's local inequality](https://www.mathnet.ru/eng/aa397) · [Theorem 2.1 in its measurable-set form](https://arxiv.org/pdf/1206.1657#page=3).

## A conjugate of almost unit modulus must lie on the circle

The mean absolute log radius is $`2h_{\rm abs}(\beta)`$. Therefore the fraction of conjugates with $`D|\ln|z||>c\eta`$ is $`O_{s,C}(\delta/\eta)`$. At the remaining conjugates outside the angular exception in (2), $`U`$ and $`V`$ have equal modulus greater than $`\eta`$ at $`e^{i\arg z}`$ by the autocorrelation identity. On the radial path to $`z`$ their derivatives with respect to log radius have modulus $`O_{s,C}(D)`$. Taking $`c`$ small makes both moduli at least $`\eta/2`$ on the path. Their log-modulus ratio has initial value zero, derivative $`O_{s,C}(D/\eta)`$, and final absolute value $`b|\ln|z||`$ by the root equation. Thus if $`b>C_{s,C}D/\eta`$ every such conjugate has modulus exactly one.

Choose $`K=\lfloor\delta^{-1/[20(s+1)]}\rfloor`$ and $`\eta=K^{-1/2}`$. The derivative condition holds when $`\delta`$ is small. Each term of (2) and $`\delta/\eta`$ is $`O_{s,C}(\delta^{1/[100(s+1)^2]})`$, absorbing the logarithm in the second term. Increasing the constant covers the remaining $`\delta`$. This proves (1).
