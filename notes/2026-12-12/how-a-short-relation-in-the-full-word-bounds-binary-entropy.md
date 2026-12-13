# How a short relation in the full word bounds binary entropy

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $S_n(x)$ the ordinary binary subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Write $h_n(x)$ for the Shannon entropy of the sum of independent fair binary digits, in natural logarithms. Suppose a signed polynomial $G$ of degree **anywhere below $n$** vanishes at $x\ne0$. Normalize it by removing an initial monomial and taking positive leading sign. Write $s$ for its normalized degree.

* If $G$ has at most four nonzero coefficients and $`\mathop{\mathrm{ord}}_p x>2s^2`$, then $h_n(x)\ge(\log p)/10$ and $|S_n(x)|\ge p^{1/10}$ for $n\ge256$. The same conclusions hold for any monic integral unit polynomial $G$ with coefficient Euclidean norm at most six provided every irreducible factor marked at $x$ has Mahler measure at least the plastic number $\theta$.
* Let $q\ge3$ be any odd prime. Suppose the four-term collision has a nonvanishing residue class of positions, meaning some $G_a(x^q)\ne0$ in $G(T)=\sum_{a<q}T^aG_a(T^q)$. If $`\mathop{\mathrm{ord}}_p(x^q)>2s^2`$, then for $n\ge256$,

```math
              h_n(x^q)\ge\frac{\log p}{3q+5},\qquad
              |S_n(x^q)|\ge p^{1/(3q+5)}.                            \tag{1}
```

In particular stride three gives exponent $1/14$ at the powered multiplier. Both bounds concern the ordinary fair binary sum. The full-width inputs use the marked-factor measure bounds from the four-term calculation. Its factor argument for a given marked divisor of the powered polynomial uses the order and nonvanishing residue class and applies independently of the word length. [Signed reciprocal factors and the odd-prime stride](when-a-short-binary-collision-forces-coverage-at-a-power.md#full-coverage-for-four-unmatched-terms-at-every-odd-prime-stride)

## Measuring the entropy hidden by an orthogonal projection

Use the evaluation lattice $`L_t=\{a\in\mathbb Z^t:\sum a_i x^i=0\bmod p\}`$, of determinant $p$. The same construction will be applied at $x^q$. Choose a real number $B>2$. Write $V_t$ for the low-slope subspace at cutoff $\log B$ in its determinant filtration, $\pi_t$ for orthogonal projection onto its orthogonal complement, and $`k_t=\mathop{\mathrm{rank}}\pi_t L_t`$. The quotient lattice $B^{-1}\pi_t L_t$ is weakly stable, meaning that every positive-rank sublattice has determinant at least one. Its nonzero vectors have length strictly greater than one because the slope cutoff includes equality. The integral exterior coordinates of sublattices make all slopes nonnegative, so $k_t\le\log p/\log B$. If $k_t=0$, then $`B L_t^*`$ is weakly stable. [Filtration, padding and the equal-rank case](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

Let $U$ be a word of $n$ independent fair bits padded by zeros to width $t\ge n$, and let $Y$ be its modular evaluation. Put

```math
       a_B=\frac{\pi e}{2B^2},\qquad
       E_B=a_B\log(1+1/a_B)+\log(1+a_B).
```

Then

```math
       H(\pi_t U\mid Y)\le k_t E_B,\qquad
       h_n(x)\ge k_n(\log2-E_B).                                     \tag{2}
```

Indeed the projections in one residue belong to a shift of $\Gamma=\pi_t L_t$. Center the Gaussian comparison at $\pi_t\mathbb E U$. For any width $\sigma>0$, the entropy bound from nonnegativity of relative entropy gives

```math
 H(\pi_t U\mid Y)
 \le \pi\sigma^{-2}\mathbb E\|\pi_t(U-\mathbb E U)\|^2
       +\log\max_z\sum_{v\in\Gamma+z}e^{-\pi\|v\|^2/\sigma^2}.
```

The variance term before multiplying by $\pi/\sigma^2$ is at most $k_t/4$, by the trace of the projected covariance. Poisson summation bounds a shifted Gaussian sum by its unshifted value. The explicit reverse Minkowski bound for the weakly stable lattice $B^{-1}\Gamma$ bounds that value by $(1-\exp[-B^2/(2e\sigma^2)])^{-k_t}$. Setting $B^2/(2e\sigma^2)=\log(1+1/a_B)$ gives the first inequality of (2). At width $n$, select $k_n$ linearly independent columns of $\pi_n$. Given the other bits, these selected bits give $2^{k_n}$ distinct equiprobable projections. Thus $H(\pi_n U)\ge k_n\log2$ and (2) follows. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

## An equal positive rank or a zero rank

Since $k_n<n$, the space $V_n$ is nonzero. Padding a polynomial by a zero on either side sends $V_t$ into $V_{t+1}$, so $k_t$ is nonincreasing from $n$ onward. By width $n+k_n$ there is either a zero rank or an equal consecutive pair $k_t=k_{t+1}>0$. At such an equal pair $V_t=P\mathbb Q[T]_{<\dim V_t}$ for a primitive integer polynomial $P$ marked at $x$. This is the equality case of $\dim(V_t+TV_t)\ge\dim V_t+1$. Every member of the integral saturation of $V_t$ vanishes at $x$ because the positive high quotient has determinant greater than one and the whole lattice has determinant $p$. [Proof of the equal-rank and saturation properties](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

Let $G$ now be any monic integral polynomial with unit constant term as in the hypotheses, marked at $x$, of degree below $n$ and coefficient norm at most $B$. In the equal-rank case the padded $G$ belongs to $V_t$, since its lattice projection has length at most $B$. Thus $P\mid G$; in particular some monic unit irreducible $Q\mid G$ marked at $x$ divides every element of $V_t$. At a conjugate $\alpha$ of $Q$, the native evaluation $Y_\alpha$ is a function of $\pi_t U$. The native maximum-atom bound gives $H(Y_\alpha)\ge n I(\log M(Q))$, where $`I(H)=v\mathop{\mathrm{arctanh}}v-H`$ and $v=\sqrt{1-e^{-2H}}$. Consequently (2) yields

```math
 h_n(x)\ge n I(\log M(Q))-k_n E_B.                                   \tag{3}
```

Here $I$ increases and $I(\log\theta)>0.23$. [Native binary fiber bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

In the zero-rank case choose any integer-valued digit $D=\sum_{\ell=1}^J c_\ell \xi_\ell$ built from $J$ independent fair bits with fixed integer weights. Write $`v_D=\mathop{\mathrm{Var}} D`$ and $H(D)$ for its entropy. For every $\sigma>0$ put

```math
 D_0=\log\sigma+\pi v_D/\sigma^2-H(D)
                   -\log(1-e^{-\sigma^2/(2eB^2)}).
```

At the width $t\le n+k_n$ of zero rank,

```math
                   (J h_n(x)/n+D_0)t\ge\log p.                       \tag{4}
```

To prove this, take independent copies of $D$ at the $t$ positions and denote their modular sum by $Z$. Given $Z$, the digit vector belongs to a shift of $L_t$. The conditional entropy argument above, now in dimension $t$ with variance $tv_D$, bounds the entropy of the digits given $Z$ by

```math
 \pi t v_D/\sigma^2+t\log\sigma-\log p
         -t\log(1-e^{-\sigma^2/(2eB^2)}).
```

Indeed Poisson summation on $L_t$ gives the factor $\sigma^t/p$ and a dual Gaussian at width $1/\sigma$. Apply the weakly stable Gaussian bound to $`B L_t^*`$ at width $B/\sigma$. It follows that $H(Z)\ge\log p-tD_0$. The $J$ independent binary rows give $H(Z)\le J h_t(x)$. Finally $h_t(x)/t\le h_n(x)/n$ for $t\ge n$. The increment $h_{j+1}-h_j$ is the mutual information between the first bit and the sum of $j+1$ bits. Appending independent noise decreases this information by data processing. This proves (4).

## Explicit parameters at the original and powered multipliers

For the original word use $B=6$, giving $E_B<0.379$. If $h_n(x)<(\log p)/10$, then (2) gives $k_n<0.221n$. The high-rank estimate (3) contradicts that entropy bound whenever $M(Q)\ge\theta$. For the zero-rank case use the six weights $(1,2,4,8,16,16)$ and $\sigma=32$. The digit is a sum of a uniform integer in $[0,31]$ and an independent bit of weight $16$, so $H(D)=(11/2)\log2$ and $v_D=597/4$. Substitution gives $D_0<0.117$. Hence (4) would require

```math
 \frac{\log p}{n}\le 1.221(0.6\log2+0.117)<0.652.
```

For $n\ge256$ the left side exceeds $(255/256)\log2>0.690$, a contradiction. For a signed polynomial with at most four terms, the order condition excludes all marked cyclotomic factors by $\varphi(m)\ge\sqrt{m/2}$. The reciprocal-polynomial calculation excludes nontorsion reciprocal factors, and Smyth's theorem supplies $M(Q)\ge\theta$.

For the powered word use the monic unit polynomial $R$ whose roots are the $`q`$th powers of the roots of $G$, including multiplicity. It has the same degree $s<n$, is marked at $u=x^q$, and its coefficient one-norm is at most $4^q$. Every irreducible factor marked at $u$ has measure at least $\theta^{5/2}>2$ by the four-term power argument. Take $B=4^q\ge64$. Then $E_B<0.009$. Suppose $h_n(u)<(\log p)/(3q+5)$. From (2) we have $k_n<0.073n$, since $q\ge3$. The measure bound easily rules out (3). In (4) take $J=2q+3$ binary weights $1,2,\ldots,2^{J-1}$ and $\sigma=3\cdot2^{J-2}$. The digit is uniform on $[0,2^J-1]$, with variance $(2^{2J}-1)/12$. Thus $\sigma/B=6$ and

```math
 D_0\le\log(3/4)+4\pi/27-\log(1-e^{-36/(2e)})<0.180 .
```

As $J/(3q+5)<2/3$, (4) would give $(\log p)/n<1.073((2/3)\log2+0.180)<0.690$, again impossible. This proves (1). [The marked-factor measure bound at the power](when-a-short-binary-collision-forces-coverage-at-a-power.md#an-exponential-bound-for-ordinary-binary-sums)
