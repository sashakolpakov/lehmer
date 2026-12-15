# The degree gain in ordinary subset counts at small Mahler measure

Let $K_n(y)$ count the distinct sums of subsets of $1,y,\ldots,y^{n-1}$. Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with conjugates $\alpha_i$, and put $H=\log M(\alpha)$, $t_i=|\log|\alpha_i||$. There are absolute $c,C,H_0>0$ such that whenever $0<H<H_0$ and $nH\ge d$,

~~~math
 \log K_n(\alpha)\ge n(H-CH e^{-c/H})+d\log(1/H)-Cd
       +\frac12\sum_{i=1}^d\log^+\min\left(\frac{nH}{d},\frac{H}{dt_i}\right).
 \tag{1}
~~~

Here $\log^+ u=\max(0,\log u)$ and $H/(dt_i)=+\infty$ at a unit-circle conjugate. There is a further additive gain in (1). For every nonempty set $S$ of conjugates closed under complex conjugation, write $b=|S|$ and $q_S=b/n+\sum_{i\in S}t_i$. One may add $\tfrac b2\log^+(H/q_S)$, still with an absolute $C$. Both the degree and the signature may vary. Two contributions of $\tfrac d2\log(1/H)$ enter (1). One comes from the collision probabilities of words with biased digits. The second comes from the volume filled by their different means.

For a prime $p$, put $n=\lceil\log_2p\rceil$ and let $x\in\mathbb F_p^\times$ have order at least $\kappa n$ for fixed $\kappa>0$. Write $s=n^{-1}\log K_n(x)$. For all sufficiently large $p$ with $s$ sufficiently small there is a marked nontorsion unit $\alpha$ at which (1) bounds $\log K_n(x)$ with an additional subtraction of $Cn e^{-c/s}$ whenever $nH\ge d$. The constants in this transfer may depend on $\kappa$. In particular, if $s\le H+H^2$, and $\nu$ is the number of its unit-circle conjugates, then as $H\to0$,

~~~math
 nH^2\ge(d+\nu)\log(1/H)+\nu\log\log(1/H)-O_\kappa(d).
 \tag{2}
~~~

The same conclusion holds at every native width with $\log K_n(\alpha)\le n(H+H^2)$. This length restriction by itself allows $H$ to tend to zero along units of increasing degree.

## Bounding collisions uniformly in the biases

Let bit $i$ have probability $p_i\in[1/4,3/4]$ of being one, with independent bits. Let $E$ be minus the logarithm of the probability that two independently sampled words with these probabilities give the same sum at $\alpha$. Put $r=\lfloor1/(2H)\rfloor$ and assume $H$ sufficiently small. Choose $k=re$ such that $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Starting at $k_0=r$, iterate $k_{j+1}=r[\mathbb Q(\alpha):\mathbb Q(\alpha^{k_j})]$. The terms divide their successors and are at most $rd$, so the sequence stabilizes. Write $\beta=\alpha^k$, $D=d/e$. Counting embeddings gives $\log M(\beta)=rH$.

Haar integration over the character torus of $\mathbb Z[\alpha]$ gives the collision probability as the integral of the product of the one-digit factors $1-4p_i(1-p_i)\sin^2(\pi y_i)$, at the evaluated phases $y_i$. Split the positions into the $k$ residue classes modulo $k$. Group the starting indices as $be+j$ for $0\le j<e$, and apply Hölder to the $r$ groups indexed by $b$. Within each group the $e$ residue classes have independent Haar characters on their copies of $\mathbb Z[\beta]$, since $1,\alpha,\ldots,\alpha^{e-1}$ are linearly independent over $\mathbb Q(\beta)$. [Power-field decomposition and character restriction](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Set $\sigma^2=r/8$. For each digit the $`r`$th power of the factor is at most $`\exp(-3r\|y_i\|_{\mathbb R/\mathbb Z}^2)`$, since $4p_i(1-p_i)\ge3/4$ and $`|\sin(\pi t)|\ge2\|t\|_{\mathbb R/\mathbb Z}`$. This exponential is bounded above by the characteristic function of the centered discrete Gaussian of parameter $\sigma$. Indeed $2\pi^2\sigma^2<3r$, and pairing opposite terms in its Poisson sum shows the characteristic function is at least $`\exp(-2\pi^2\sigma^2\|t\|_{\mathbb R/\mathbb Z}^2)`$.

A residue class of length $L$ therefore costs at most the probability that $L$ independent Gaussian digits sum to zero at $\beta$, with the product of these bounds raised to power $1/r$. We have $L\ge\lfloor n/k\rfloor\ge D$. Its relation lattice has as integral basis the first $L-D$ consecutive shifts of the monic minimal polynomial of $\beta$. Their squared Gram–Schmidt lengths $\rho_j$ decrease with $j$ because each extra preceding shift enlarges the space used to approximate the last shift. Each $\rho_j\ge e^{2rH}$ by Jensen's formula and Parseval applied to a monic real cofactor times the minimal polynomial.

Put $a_j=\log\rho_j-2rH$ and $\widetilde a_j=\min(1,a_j)$. Summing the Gaussian mass in the Gram–Schmidt coordinates from the first coordinate onward gives the upper bound $\prod_j D_{\sigma/\sqrt{\rho_j}}$, where $D_z=\sum_{h\in\mathbb Z}\exp(-h^2/(2z^2))$. A shifted one-dimensional sum is largest at zero by Poisson summation. Replace $\rho_j$ by its lower bound $e^{2rH+\widetilde a_j}$. All the resulting variance parameters squared are at least $c/H$. Poisson summation gives $D_z=\sqrt{2\pi}z(1+O(e^{-c/H}))$ there, and $D_{\sigma}\ge\sqrt{2\pi}\sigma$ in the normalizing denominator. Summing the logarithms of the normalized bounds to power $1/r$ gives

~~~math
 E\ge n(H-CH e^{-c/H})
       +d\big(\log(\sqrt{2\pi}\sigma)-rH\big)
       +\frac1{2r}\sum_{\text{classes}}\sum_j \widetilde a_j .
 \tag{3}
~~~

The degree term in this display is $\tfrac d2\log(1/H)-O(d)$.

## Retaining the radial terms after truncation

For a class of length $L$ let $J$ count the initial $a_j>1$, put $B=D+J$ and $m=\lfloor L/B\rfloor\ge1$. In the power basis of $\beta$, let $w_h$ be the column for $\beta^h$, $Q$ multiplication by $\beta$, and $`G_b=\sum_{h<b}w_hw_h^*`$. For $b\ge D$ the complementary minors of the first $b$ columns and of their primitive relation basis agree in absolute value, since the first $D$ columns are the identity. Hence $\det G_b=\prod_{j\le b-D}\rho_j$. Conjugate by $G_B^{-1/2}$ and triangularize $G_B^{-1/2}Q^B G_B^{1/2}$ unitarily. In the concatenation of its first $m$ powers choose one column per diagonal index from any power. The chosen minors are triangular. Cauchy–Binet therefore gives, over the conjugates $\gamma_i$ of $\beta$,

~~~math
 \frac{\det G_{mB}}{\det G_B}
       \ge\prod_{i=1}^D\sum_{h=0}^{m-1}|\gamma_i|^{2Bh}.
~~~

Subtract $2(mB-B)rH$ from the log of the right side by factoring out the largest term of each sum. To the left, all ratios past the first $J$ are untruncated. Discard the nonnegative terms after $mB$ and restore the first $J$ terms. This proves

~~~math
 \sum_j \widetilde a_j\ge J+
   \sum_{i=1}^D\log\sum_{h=0}^{m-1}\exp(-2Bh|\log|\gamma_i||).
~~~

Each sum over $h$ is at least $c\max(1,\min(L/B,1/(B|\log|\gamma_i||)))$. Indeed $m\ge L/(2B)$, and all the terms through the integer part of $1/(2B|\log|\gamma_i||)$ are at least $e^{-1}$. Replacing $B$ by $D$ in this estimate costs at most $D\log(1+J/D)\le J$ in the sum of logarithms. Also $L/D\ge n/(2kD)\ge nH/d$ and $1/(D|\log|\gamma_i||)=1/(rdt_i)$ for any conjugate $\alpha_i$ mapping to $\gamma_i$. As each $\gamma_i$ has $e$ extensions, the last term in (3) thus bounds the radial term in (1) from below up to $O(d)$. [Complementary minors and triangular block estimate](a-uniform-binary-width-from-paired-conjugates-and-radial-volumes.md#radial-volumes-across-a-binary-progression)

## Volume from the means of the biased words

Let $v_i$ be the columns of $1,\alpha,\ldots,\alpha^{n-1}$ in their real power-basis coordinates, multiplied on the left by the inverse square root of the matrix of summed outer products. Thus $\sum v_i v_i^{\mathsf T}=I_d$. The diagonal entries $`\ell_i=\|v_i\|^2`$ of the associated projection satisfy

~~~math
 \ell_i\le C\left(\frac{d}{\sqrt{(i+1)(n-i)}}+H\right),
 \qquad \sum_{i\lt n}\ell_i\sqrt{\ell_i/H}\le C'd.                     \tag{4}
~~~

For the first inequality the conjugate-evaluation matrix has the same complex row space by the invertible Vandermonde change of basis. Use the finite Fourier projection estimate in the linked proof. Before the reflection of zeros, its bound is $Cd/\sqrt{(i+1)(n-i)}$ after choosing the nearer end. Each prescribed zero $z$ inside the disk adds a deficit bounded by $1-|z|^2$. Their sum is at most $2\sum_{|z|<1}-\log|z|=2H$ because $\alpha$ is a unit. Reversal replaces all zeros by their inverses, for which the same estimate holds. These are the only uses of the annulus restriction in that proof. For the second inequality, where $\ell_i\le 2CH$ use $\sum\ell_i=d$. On the remaining sites use $\ell_i\le2Cd/\sqrt{(i+1)(n-i)}$. The sum of these upper bounds to power $3/2$ is $O(d^{3/2}/\sqrt n)$ by splitting at the midpoint, and $nH\ge d$. [Finite Fourier projection estimate with interior zeros](binary-growth-from-conjugates-in-a-thin-annulus-without-angular-separation.md#a-finite-fourier-estimate-for-the-chosen-annulus)

We estimate the sum of absolute $d$-dimensional minors of the normalized column matrix $V$. For the extra gain choose a set $S$ with $q_S<H$. Its real evaluation row space has dimension $b$. Complete an orthonormal basis of this space to one of the full row space, writing the two blocks of rows as $U$ and $R$. This is an orthogonal change in $V$. Let $u_i$ and $z_i$ be the diagonal entries of the projections for $U$ and $R$. We have $z_i\le\ell_i$. The same proof as (4) with the $b$ selected conjugates bounds $u_i$ by $Cb/\sqrt{(i+1)(n-i)}+Cq_S$. In either orientation the sum of the interior-zero deficits is at most $2\sum_{i\in S}t_i$. Since $nq_S\ge b$, this gives $\sum u_i\sqrt{u_i/q_S}\le Cb$. For the ordinary bound with no selected conjugates take $b=0$ and omit $U$.

For a row-orthonormal $h$-by-$`n`$ matrix $A$ let $l_i$ be its squared column norms. Give its $h$-element column sets $I$ the probabilities $p_I=|\det A_I|^2$, which sum to one by Cauchy–Binet. For any $q>0$, Hadamard, weighted Cauchy–Binet, and the arithmetic-geometric mean give

~~~math
 \mathbb E\frac{|\det A_I|}{q^{h/2}}
 \le\sum_I p_I\prod_{i\in I}\sqrt{l_i/q}
 =\det\!\left(A\mathop{\mathrm{diag}}(\sqrt{l_i/q})A^*\right)
 \le\left(\frac1h\sum_i l_i\sqrt{l_i/q}\right)^h .
~~~

The empty minor has magnitude one. Use this estimate for $U$ at $q=q_S$ and for $R$ at $q=H$. Their respective bounds are $C^b$ and $(Cd/(d-b))^{d-b}$, interpreting the latter as one for $b=d$. The second is at most $e^{C'd}$ since $h\log(d/h)\le d$. Under the product of the two independent minor laws, Markov bounds the probability that $|\det U_J\det R_K|$ exceeds $e^{Ad}q_S^{b/2}H^{(d-b)/2}$ by $e^{-(A-C'')d}$.

For a full column set $I$, Laplace-expand its minor along the rows of $U$. Call the signed sums over products below or equal to this threshold $g_I$ and the sums over larger products $b_I$. Each expansion has at most $2^d$ terms, so $|g_I|\le 2^de^{Ad}q_S^{b/2}H^{(d-b)/2}$. Also $\sum_I|b_I|^2\le2^de^{-(A-C'')d}$ by Cauchy–Schwarz within each expansion. Indeed, each disjoint pair $(J,K)$ occurs at most once overall, and the sum of the squares of the large products is at most the exceptional probability just bounded. Choose an absolute $A$ making this squared norm at most $1/4$. Since the full minor vector has squared norm one, taking its inner product with the good and bad parts yields

~~~math
 1\le\max_I|g_I|\sum_I|\det V_I|+1/2,\qquad
 \log\sum_I|\det V_I|
   \ge\tfrac d2\log(1/H)+\tfrac b2\log(H/q_S)-Cd .
~~~

The zonotope $Z=\sum_{i<n}[-v_i/4,v_i/4]$ has volume $2^{-d}\sum_I|\det V_I|$ by the parallelotope volume formula.

Every $y\in Z$ is the mean of the centered normalized endpoint $v(X)$ with an allowed vector of bit probabilities. Its trace variance is at most $d/4$. If $E_0$ is the uniform lower bound from (3), then Cauchy–Schwarz and Jensen give

~~~math
 \sum_{x\in\mathrm{supp}(X)}e^{-2\|v(x)-y\|^2}
 \ge e^{E_0}\left(\mathbb E e^{-\|v(X)-y\|^2}\right)^2
 \ge e^{E_0-d/2}.
~~~

Integrate over $Z$. The Gaussian integral in $y$ for each fixed endpoint is at most $(\pi/2)^{d/2}$. This proves $`\log K_n(\alpha)\ge E_0+\log\mathop{\mathrm{vol}} Z-O(d)`$ and completes (1). [Integrating the bounds for all biases](the-exact-first-width-series-through-stable-degree-55.md#counting-endpoints-with-variable-bit-probabilities)

## Transfer at the original prime and the moving target

Let $u$ be minus the logarithm of the most likely endpoint under fair bits, divided by $n$. Since that endpoint has probability at least $1/K_n(x)$, $u\le s$. The observed-atom lift at $w=(\log2)(\log p)/(8nu)$ provides a marked nontorsion unit for the stated order and prime-width hypotheses. In each modular fiber the words have at most $\exp(Cn(1+w)e^{-2w})$ different projected points, and words with the same projected point represent the same native endpoint. Summing this bound over the $K_n(x)$ modular fibers gives

~~~math
 \log K_n(x)\ge\log K_n(\alpha)-Cn e^{-c/s}.
 \tag{5}
~~~

This gives the asserted transfer for every qualifying prime. [Observed-atom lift and the number of projected points per modular fiber](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#the-prime-and-the-original-endpoint-probabilities)

To deduce (2), the crossing hypothesis and (5) give $n^{-1}\log K_n(\alpha)\le H+H^2+O_\kappa(e^{-c_\kappa/H})$. For all widths the fair-digit Gaussian bound in the linked finite-rank lemma gives
$\log K_n(\alpha)/n\ge H-CH e^{-c/H}+\tfrac12\min(d/n,1/r)\log(c/H)$. Indeed its rank term is $\min(d,n/r)\log D_{\sigma e^{-rH}}$ and its other term follows by Poisson summation with $r=\lfloor1/(2H)\rfloor$. If $nH<d$ the minimum is at least $H$, which rules out a crossing for small $H$. [Gaussian comparison at widths below the degree threshold](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Now $nH\ge d$. Take $S$ to be the $\nu$ unit-circle conjugates if $\nu>0$, so $q_S=\nu/n$, and keep their additional contributions in (1). This gives

~~~math
 n\big(H^2+O_\kappa(e^{-c_\kappa/H})\big)
       \ge d\log(1/H)+\nu\log(nH/d)-Cd .
~~~

First discard the nonnegative term to get $nH^2/d\ge\tfrac12\log(1/H)$ for small $H$. Substituting this lower bound for the logarithmic term gives an explicit lower target of size $O(d\log(1/H))$. Dividing that target by $1+O_\kappa(e^{-c_\kappa/H}/H^2)$ costs $O_\kappa(d)$. This proves (2) at the prime and, omitting (5), at the algebraic unit.
