# Concentration on the original prime word from its reflected pairs

Let $p$ be prime, $Q=\log p$, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ with $x\ne x^{-1}$. Suppose $P\in\mathbb Z[T]$ is a monic irreducible reciprocal unit polynomial of degree $d$, $P(x)=0\pmod p$, and $0\le H=\log M(P)\le A$. Fix $0<\epsilon<4$ and suppose

~~~math
                       d\le (4-\epsilon)Q/\log n.                         \tag{1}
~~~

Let $B_n$ be the ordinary sum $\sum_{j<n}b_jx^j$ with independent fair bits and let $D_n(q)=\sum_{j<n}a_jx^j$ have independent integer digits of probabilities $q^{t^2}/\sum_{s\in\mathbb Z}q^{s^2}$, with $0<q<1$ fixed. Here and below the power indices start at zero. At every sufficiently large prime, with no order or positive lower measure assumption,

~~~math
 \max_{y\in\mathbb F_p}\max\{\Pr(B_n=y),\Pr(D_n(q)=y)\}
      \le \exp\!\left[-\frac d4\log(n/d)+O_{A,\epsilon,q}(d)\right].   \tag{2}
~~~

The probability for $D_n(q)$ is the theta sum on the coset $\{v\in\mathbb Z^n:\sum_{j<n}v_jx^j=y\}$ divided by $(\sum_t q^{t^2})^n$. In particular (2) bounds the centered value at $y=0$. It also bounds the probability that two ordinary fair words agree, and gives at least $\exp(cn\log\log n/\log n)$ distinct ordinary sums when $d$ is comparable with $Q/\log n$. The maximum-atom estimate concerns each individual residue.

The reflected resultant estimate, including the factor $1/2$ in the coefficient norm and the repeated quadratic-character example, was already proved in the archive. The two-reading theorem there also proves exact joint evaluation at $x,x^{-1}$ in the range used here, and derives the square-root support inequality per scalar reading. We use those results to estimate the concentration of a *single* reading by pairing reflected positions and integrating on the trace field. [Reflected resultant and quadratic-character example](../../research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md#evaluating-a-bounded-word-on-a-full-conjugacy-class) · [Two-reading theorem](../2026-12-13/full-binary-partition-lifting-at-twice-the-resultant-degree-threshold.md#two-readings-at-a-reciprocal-source)

## A bounded signed return after pairing the positions

Choose $0<\delta\le\min(1/2,\epsilon\log 2/(16(A+1)))$ and let $m=2k+1$ be the largest odd integer at most $\delta n$. For every signed palindrome $U$ of width $m$, $U(x)=0$ implies $P\mid U$. Indeed $U(T)=T^{m-1}U(1/T)$ makes it vanish at both $x$ and $x^{-1}$. The two-reading theorem applies since $m\le\delta Q/\log2+O(1)$ and $\delta A/\log 2+(4-\epsilon)/2<2$. Equivalently, two distinct common roots force $p^2\mid\operatorname{Res}(P,U)$, while the preceding resultant bound makes any nonzero resultant smaller than $p^2$. The implication includes palindromes with zero endpoints. Every native equality reduces at $x$.

Write $h_u(t)=1-u\sin^2(\pi t)$ for $0<u<1$. It is the characteristic function of a signed digit with masses $u/4,1-u/2,u/4$ at $-1,0,1$. The modulus of the fair-bit characteristic function is $|\cos(\pi t)|\le h_{1/2}(t)$ by concavity of the square root. For the centered integer Gaussian, Jacobi's product bounds its nonnegative characteristic function by $h_u(t)$ with $u=4q/(1+q)^2$. Fourier inversion and absolute values therefore bound the probability of **any** specified residue by the character average of the product of the corresponding $h_u$ factors. All factors lie in $[0,1]$. [Normalized centered theta characteristic function](the-centered-theta-value-of-the-original-relation-lattice-and-binary-collisions.md#all-positive-nomes)

For every pair of angles $a,b$,

~~~math
                       h_u(a)h_u(b)\le h_{u/4}(a+b).
~~~

Indeed the loss on the left is at least $u(\sin^2(\pi a)+\sin^2(\pi b))/2$, and $\sin^2(\pi(a+b))\le 2(\sin^2(\pi a)+\sin^2(\pi b))$. Keep the $2k$ sites reflected about site $k$ in the prefix and drop the other factors. The character average is now bounded by the zero probability for independent bounded signed digits with parameter $u/4$ on the $k$ jumps $x^k(x^j+x^{-j})$, $1\le j\le k$. Every such zero word is a palindrome of width $m$. Its zero probability thus equals the native zero probability on $t_j=\alpha^j+\alpha^{-j}$ for a complex root $\alpha$ of $P$, after dividing out the nonzero factor $\alpha^k$. A related signed-packet comparison on the original word treats sparse returns with prescribed symmetries. [Prescribed pairs and their Fourier phases](../2026-12-09/short-signed-returns-with-prescribed-symmetries-on-the-original-prime-word.md#a-pointwise-comparison-on-the-original-character-group)

## Integration over disjoint trace bases

The field $F=\mathbb Q(\alpha+\alpha^{-1})$ has degree $d/2$ since $\alpha\mapsto\alpha^{-1}$ is a nontrivial automorphism of $\mathbb Q(\alpha)$ and $\alpha$ satisfies a quadratic over $F$. The traces of any $d$ consecutive powers span $F$ over $\mathbb Q$, since the powers span $\mathbb Q(\alpha)$ and the relative trace onto $F$ is surjective. From each of $\ell=\lfloor k/d\rfloor$ disjoint blocks choose $d/2$ independent traces. Omit the remaining factors from the native zero-probability integral over the dual of the lattice generated by the traces. For each selected block the coordinate map from that torus onto the $(d/2)$-torus preserves Haar probability, since the selected traces have full rank even if their index exceeds one. [Native trace bases](../../research/lehmer-mahler-measure/palindromic-binary-blocks-multiply-without-spacers-at-reciprocal-units.md#a-necessary-starting-length-for-full-palindrome-alphabets) · [The ordinary power-basis integral](the-degrees-and-theta-series-at-a-long-binary-reaching-width.md)

Hölder's inequality for the $\ell$ block products, with all exponents equal to $\ell$, bounds the probability by

~~~math
          \left(\int_0^1 h_{u/4}(t)^\ell\,dt\right)^{d/2}
                         \le (C_u/\sqrt\ell)^{d/2}.
~~~

Here $\sin(\pi t)\ge2\|t\|$ on $[0,1]$ and $1-z\le e^{-z}$. Since $k\asymp_{A,\epsilon} n$ and $d=O(n/\log n)$, this proves (2). At the degree cutoff its exponent is sublinear in $n$. When $H$ also has a fixed positive lower bound, the earlier two-reading support inequality and native entropy estimate already give a positive exponential support rate. [Native entropy bound at every width](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

In that fixed positive height range the same two original laws have exponentially small mass at every residue. Indeed a length-$n$ list with at least $\exp(cn)$ binary sums has a dissociated subset of at least $c'(c)n$ sites by the lexicographic representative bound. Drop the other factors directly in the original character integral with parameter $u$. The signed law on a dissociated subset returns to zero only when every digit vanishes, giving the upper bound $(1-u/2)^{c'n}$. [Dissociated rank from original support](../2026-12-15/near-complete-equal-partitions-of-sampled-power-positions.md)
