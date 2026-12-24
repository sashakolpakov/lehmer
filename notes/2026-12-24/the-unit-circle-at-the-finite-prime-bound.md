# The unit circle at the finite prime bound

## The bound for an ordinary binary word

Let $p$ be any odd prime, $`1\le n\le\lceil\log_2p\rceil`$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Write

~~~math
  g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
  t=\ln n,\quad Z=\frac{t}{\ln t},\quad W=Z^{-3},\quad
  \rho_*=\frac{4t}{27W},\quad d_*=\frac{2n}{t\rho_*}.
~~~

Use the [finite maximum in (1)](the-degree-correction-in-the-finite-prime-bound.md#a-lower-bound-at-every-multiplier), denoted by $F(t)$, and put

~~~math
          c=\tfrac32-\ln4,\qquad C_{\rm tr}=\ln(4\pi)+\gamma+1 ,
~~~

where $\gamma$ is Euler's constant. Uniformly as $n\to\infty$,

~~~math
        \boxed{\displaystyle
              g\ge F(t)+\frac{C_{\rm tr}-o(1)}{\rho_*}.}             \tag{1}
~~~

This applies also to any nonnegative order of Rényi entropy per bit, including Shannon entropy and minus the log largest atom per bit, for a fair binary word. One may take a nontorsion algebraic unit $\alpha$ in place of $x$ and use its number field, including the interpolated entropy in the [degree estimate](the-degree-correction-in-the-finite-prime-bound.md#the-degree-cost-in-a-single-binary-word).

More precisely consider any sequence with

~~~math
                 g\le (9/4+o(1))W .
~~~

At a prime there is then a nontorsion unit $\alpha$ with the same binary partition. Use the unit directly in the number field version. Write $d=\deg\alpha$, $H=\ln M(\alpha)$ and

~~~math
              \eta=\frac{\#\{\sigma:|\sigma\alpha|\ne1\}}d .
~~~

Select any maximizing weights in $F(t)$ and use their $B,S,\rho$. With $`\ln_+ y=\max(0,\ln y)`$,

~~~math
 \boxed{\displaystyle
 \rho(g-F(t))\ \ge
 \ C_{\rm tr}-\eta
 +\frac{\eta}{S}\ln_+\frac{e^{-c}\eta}{BH}
 -o(1).}                                                            \tag{2}
~~~

Here $B\sim Z/2$, $S\sim3/2$, $`\rho\sim\rho_*`$ and $H\sim(9/4)W$. In particular the following statements hold.

* If $`\rho_*(g-F(t))=O(1)`$ then $\eta=O(1/\ln Z)$. At equality in (1) up to $`o(1/\rho_*)`$ the stronger $\eta=o(1/\ln Z)$ holds.
* If $`\liminf\eta\ge\eta_0>0`$, then $`\rho_*(g-F(t))\ge(4\eta_0/3-o(1))\ln Z`$. A positive proportion of conjugates off the circle costs a logarithmic term even if these conjugates carry arbitrarily little of the log measure.

The proof charges close pairs directly in a determinant with real weights. This lets us use the signature of the trace field. The bound $F(t)\sim(9/4)W$ still tends to zero.

## Combining charges at nearby nodes

For distinct nonzero complex nodes $`z_i`$ and positive real weights $`w_i`$ put

~~~math
  N=\sum_i w_i,\qquad
  D_{ij}=\frac{|z_i-z_j|}{\max(|z_i|,|z_j|)},\qquad
  L_N(w)=w^2\left(\ln(N/w)+c\right).
~~~

The [folding and Chebyshev row argument](the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights) gives

~~~math
              \sum_{i\ne j}w_i w_j\ln D_{ij}
                        \le\sum_i L_N(w_i).
~~~

Indeed the folded product is bounded by its maximum on the circle for integral multiplicities. Approximate $`w_i`$ by $`\lfloor Rw_i\rfloor/R`$, divide the log bound for the squared determinant by $R^2$ and let $R\to\infty$.

For any partition of the indices we may **subtract** the sum of the following quantities over its parts $A$, with $`w_A=\sum_{i\in A}w_i`$,

~~~math
        \sum_{i\in A} L_N(w_i)-L_N(w_A)
                      -\sum_{\substack{i,j\in A\\i\ne j}}w_i w_j\ln D_{ij}.
                                                                         \tag{3}
~~~

Choose one representative independently in each part, with probabilities $`w_i/w_A`$, and assign it weight $`w_A`$. The expected contribution between distinct parts is exactly the original contribution between them. The within-part terms are known. Applying the preceding inequality to each choice proves (3).

In particular each disjoint pair of equal weights $w$ allows a saving

~~~math
                2w^2\ln_+\frac{4e^{-c}w}{N D_{ij}} .                  \tag{4}
~~~

Use singletons whenever combining would give a negative saving. All the savings can be imposed together with the radial term of the folded determinant, since only the normalized distances have been used.

## Reciprocal pairs and the trace field

The argument for [the degree cost (7)](the-degree-correction-in-the-finite-prime-bound.md#the-degree-cost-in-a-single-binary-word) only uses $g\le(9/4+o(1))W$ through that equation. It supplies the lift, $H\sim(9/4)W$, and

~~~math
            g=H+(1+o(1))dt/(2n),\qquad \ln d_0\sim t,
~~~

where $`d_0`$ is the degree of the product $\xi$ of the conjugates of $\alpha$ having torsion quotient with $\alpha$. Its minimal polynomial $P$ has log measure $H$ and the same fraction $\eta$ of roots off the circle. Indeed the classes have equal size and the moduli are constant within each class. In particular $\eta>0$ by Kronecker's theorem.

The polynomial $P$ is eventually reciprocal by [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169). In the weighted determinant use only pairs of original conjugates $z,1/\bar z$ with $`|z|>1`$. There are $`\eta d_0/2`$ pairs, of weights one in the normalization of the degree estimate, with $`N=d_0 B`$. If $`v=\ln|z|`$, the distance in (4) is $1-e^{-2v}\le2v$. The average of $v$ over these pairs is $`2H/(\eta d_0)`$. By convexity of $`v\mapsto\ln_+(a/v)`$ for $a>0$, (4) saves at least

~~~math
            \eta d_0\ln_+\frac{e^{-c}\eta}{B H}.
~~~

Thus the [weighted determinant bound (4)](the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights) strengthens to

~~~math
      \ln d_0-\frac{\ln|\mathop{\mathrm{disc}}P|}{d_0}
            \ge\lambda-\rho H+
                       \frac{\eta}{S}\ln_+\frac{e^{-c}\eta}{B H}.     \tag{5}
~~~

This inequality works directly for every reciprocal reduced polynomial with the indicated weights, without a hypothesis on binary sums.

Put $K=\mathbb Q(\xi)$ and $E=\mathbb Q(\xi+\xi^{-1})$. The extension $K/E$ has degree two by reciprocity and $\xi\ne\xi^{-1}$. At least $(1-\eta)[E:\mathbb Q]$ embeddings of $E$ are real, since the inverse pairs on the unit circle have real trace. The order discriminant, the tower discriminant formula and the [unconditional discriminant bound (3) in Elkies's notes](https://people.math.harvard.edu/~elkies/M229.19/disc.pdf#page=2) give

~~~math
 \frac{\ln|\mathop{\mathrm{disc}}P|}{d_0}
    \ge\frac{\ln|\mathop{\mathrm{disc}}K|}{d_0}
    \ge\frac{\ln|\mathop{\mathrm{disc}}E|}{[E:\mathbb Q]}
    \ge\ln(4\pi)+\gamma+1-\eta-o(1).                               \tag{6}
~~~

Here $`[E:\mathbb Q]=d_0/2\to\infty`$. The signature is used in the trace field, where the real proportion approaches one as $\eta$ decreases.

By the definition of $F(t)$, for $z=\rho dt/(2n)$ we obtain from (5)

~~~math
 \begin{aligned}
 \rho(g-F(t))\ \ge\ &
   (1+o(1))z-1-\ln z+\ln(d/d_0)
   \\ &+\frac{\ln|\mathop{\mathrm{disc}}P|}{d_0}
             +\frac{\eta}{S}\ln_+\frac{e^{-c}\eta}{B H}.
 \end{aligned}                                                       \tag{7}
~~~

Even for varying $z>0$ the first three terms through $-\ln z$ have sum at least $-o(1)$ by minimizing in $z$. With (6) this proves (2).

For a bounded upper value of $`\rho_*(g-F(t))`$, the logarithm in (2) is at least $\ln Z-O(1)$ if $\eta\ge1/Z$. Thus $\eta=O(1/\ln Z)$. Substitution gives (1) since any violation by a fixed amount on this scale would be in this bounded regime. At equality, (7) gives $\eta\ln Z\to0$, $`d/d_*\to1`$, $`d=d_0`$ eventually, and the root discriminants of $P,K,E$ all tend to $4\pi e^{\gamma+1}$. For $\eta$ bounded below by a positive constant the logarithm in (2) is $2\ln Z+O(1)$, proving the other assertion.

## Separation of the powered angles at equality

At equality in (1) one can also apply (4) to pairs inside each powered list. For each $j$ of positive weight take any disjoint pairs within the roots of the polynomial $`P_j`$ on the $`j`$th powers of the roots of $P$. Let $`m_j`$ count the chosen pairs for which

~~~math
                D_{ih}\le \frac{u_j}{d_0 B}.
~~~

The saving in (7) contributed by these pairs is at least

~~~math
              \frac{2(\ln4-c)}{d_0 S}\sum_j u_j^2 m_j .
~~~

For this statement replace the reciprocal pairs by the new pairs, with (6) unchanged. Thus the sum is $`o(d_0)`$. In particular all but $o(Z^2)$ primes in $[Y/4,Y/2]$, with $Y=4Z^2\ln Z/3$, have the following property. One can remove $`o(d_0)`$ roots and the remaining roots on the unit circle have mutual angular distance at least $`1/(2d_0 Z^2)`$ radians. Indeed the [weight estimate after (8)](the-degree-correction-in-the-finite-prime-bound.md#further-restrictions-at-bounded-scaled-difference) gives $`u_j\ge1/(2Z)`$ for all but $o(Z^2)$ primes there. Use a maximal matching of the close pairs at each such prime, discard the endpoints and apply the bound on the sum, with a threshold tending to zero sufficiently slowly. Since $B\sim Z/2$, chord length gives the asserted angle bound. One may discard the roots off the circle too since their proportion is $\eta=o(1)$.

The argument gives necessary conditions for approaching (1). It leaves open whether such a sequence exists and whether $g$ has a positive uniform lower bound.
