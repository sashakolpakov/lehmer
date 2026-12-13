# Which linear projections retain the growth of the powered readings?

Let $\beta>1$ be a fixed Salem number of degree $d$, put $K=\mathbb Q(\beta)$ and $h=\log\beta$, and let $J\subseteq\{1,\ldots,t\}$ be nonempty. For a binary polynomial $W$ of width $n$ let $X(W)=(W(\beta^j))_{j\in J}$. Suppose the packet has its full support exponent,
\[
 \log|\{X(W)\}|=nh\sum_{j\in J}j+O_{\beta,J}(\log(2n)).
\]
The simultaneous-digit bound proves this whenever $t^2(1-\beta^{-1})<1/4$. Each single reading has at most $C_{\beta,J}(2n)^{d-2}\beta^{jn}$ values by separation at the expanding embedding. [Full packet exponent and scalar upper bound](when-the-first-power-readings-attain-the-triangular-growth-rate.md#rounding-simultaneous-real-power-sums)

For every fixed matrix $C$ over $K$, let $B$ be a basis of its columns that maximizes $\sum_{i\in B}i$, with columns labeled by their original reading. Then
\[
           \log|\{C X(W)\}|=nh\sum_{i\in B}i+O_{\beta,J,C}(\log(2n)).
\]
For a nonzero scalar linear combination, the exponent is $h$ times its largest active stride. The formula holds on the same words modulo every sufficiently large reducing prime with $n=\lfloor\log_2p\rfloor$, provided $th<\log 2$. Denominators of the fixed coefficients exclude only finitely many primes.

To prove the formula, examine the columns in descending stride order, retaining each column independent of the previously retained ones. This gives a maximizing basis by the greedy basis theorem. Expressing the output in this basis is injective, and the $i$th basis coordinate receives only inputs of stride $j\le i$. Its expanding real value therefore has magnitude $O(\beta^{in})$. At the contracting embedding it stays bounded, and at each unit-circle embedding it has magnitude $O(n)$. All values are in one fixed fractional ideal. After clearing a fixed denominator, the algebraic norm of any nonzero difference is a nonzero integer. Distinct real values thus have separation at least $c(2n)^{-(d-2)}$. Multiplying the resulting upper counts on the basis coordinates gives the asserted upper exponent.

For the lower bound, fix all readings outside $B$ on a largest fiber. Dividing the full packet count by the product of the outside scalar upper bounds leaves $\exp(nh\sum_{i\in B}i-O(\log(2n)))$ distinct values on $B$. Independence of the chosen columns makes $C$ injective on this fiber. For the prime assertion each original output coordinate difference, after clearing denominators, has absolute norm at most $C'(2n)^{d-2}\beta^{tn}<p$ eventually. Equality after reduction therefore implies native equality.

## The coefficient height needed to recover all readings in a single scalar

For any nonzero row $c=(c_j)_{j\in J}$ in $K^J$ use the multiplicative projective height over $K$,
\[
             H_K(c)=\prod_v\max_j|c_j|_v^{[K_v:\mathbb Q_v]}.
\]
Here the absolute values extend the usual ones of $\mathbb Q$ and the product is invariant under nonzero scalar multiplication. Write $m=\max\{j:c_j\ne0\}$. Even if $c$ varies with $n$,
\[
       |\{cX(W)\}|\le 1+C_{\beta,J}(2n)^{d-2}\beta^{mn}H_K(c).
\]
Indeed put $M_v=\max_j|c_j|_v$. Every output difference is at most $M_v$ at each finite place, at most $C M_v$ at the contracting place and at most $C n M_v$ at each unit-circle embedding. The product formula implies expanding-place separation at least $c_0(2n)^{-(d-2)}/\prod_{v\ne +}M_v^{[K_v:\mathbb Q_v]}$. All expanding-place outputs lie in an interval of length $O(M_+\beta^{mn})$. This proves the estimate. It is also an upper bound for the image after any defined reduction of the row.

In particular, faithful scalar encoding of a full-rate packet requires
\[
               \log H_K(c)\ge nh\left(\sum_{j\in J}j-m\right)-O(\log(2n)).
\]
The bound is attainable to logarithmic error with $m=\max J$. Order the strides increasingly, put $b_{\min J}=0$, and for consecutive $i<j$ set $b_j=b_i+in+g$ with $g=\lceil C_1\log(2n)\rceil$. Use coefficients $c_j=\beta^{b_j}$. Distinct scalar $j$th readings have expanding-place separation at least $c_2(2n)^{-(d-2)}$. Take the largest stride $j$ at which two tuples differ. After multiplication by $\beta^{b_j}$ their difference there exceeds the sum of all earlier differences, whose magnitude is $O(\beta^{b_j-g})$, if $C_1$ is large enough. The code is injective even on the full Cartesian product of the marginal supports. Each contribution uses different ordinary digit positions, so its image belongs to $S_L(\beta)$ at width
\[
 L=n\sum_{j\in J}j+O_{\beta,J}(\log(2n)).
\]
Since $\beta$ is a Salem unit, $\log H_K(c)=h b_m=nh(\sum_{j\in J}j-m)+O(\log(2n))$. If $h\sum_{j\in J}j<\log 2$, every nonzero codeword difference at this width has absolute norm below $p$ eventually at $n=\lfloor\log_2p\rfloor$, so the encoding stays injective modulo every sufficiently large reducing prime.

Conversely $|S_L(\beta)|\le C(2L)^{d-2}\beta^L$ shows that even an arbitrary injection of the full-rate packet into length-$L$ ordinary sums needs $L\ge n\sum_{j\in J}j-O(\log(2n))$ (the inequality is immediate when $L>n\sum j$). The same counting lower bound holds at the stated reducing primes. This determines the ordinary width cost of faithful encoding on these fixed Salem sources. It leaves open a uniform lower bound for the ordinary exponent as the source varies.
