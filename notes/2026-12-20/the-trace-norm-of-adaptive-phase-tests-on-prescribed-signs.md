# The trace norm of adaptive phase tests on prescribed signs

One can choose an entire matrix of characters **after seeing all sampled positions**. When the rows have bounded squared mass, the sum of the singular values must be sublinear on every sequence of small-measure units, outside an exponentially small exception. The conclusion includes matrices with no distinguished diagonal.

Use offers of magnitudes one and three in the [prescribed sign test](moving-each-prescribed-sign-by-at-most-one-at-one-exact-size.md). These give three complementary binary readings per site. Randomly revealing one of the three permits a spectral test on both signs, even though the joint sign distribution may have only half the entropy of independent signs.

## The test

Let $\beta$ be nontorsion algebraic units of degree $d$, $H=\ln M(\beta)\to0$, $n\to\infty$, $d\ln(6n)=o(nH)$, and $nH/k\to\rho\in(0,\ln2)$. Fix $\delta>0$. Take uniform $k$-sets $K\subset[0,n)$ with successive gaps greater than $g\ge2$, $gk/n\le1-\delta$, on the line. For each sample choose any $k$ additive characters $\chi_j$ of $\mathbb Z[\beta]$ taking values in $\mathbb R/\mathbb Z$. Let

~~~math
                A_{ji}=\langle\chi_j(\beta^i)\rangle
                              \qquad(1\le j\le k,\ i\in K)
~~~

where the angle brackets give the representative in $[-1/2,1/2)$. Write $`\|A\|_*`$ for the sum of its singular values.

**Theorem.** For any fixed $C,\epsilon>0$, the probability that there exists a choice with

~~~math
            \max_j\sum_i A_{ji}^2\le C,\qquad
                         \|A\|_*\ge\epsilon k                       \tag{1}
~~~

is at most $e^{-ck}$ for some $c>0$ at all sufficiently late inputs.

At a reduction $x$ modulo a prime $p$, this includes $A_{ji}=\langle a_j x^i/p\rangle$ with the $a_j$ chosen separately after seeing $K$. These characters pull back to the order. If a positive proportion of sites $s$ each admit one such bounded row with $|A_{ss}|$ bounded below by a positive constant, (1) follows by testing against a signed diagonal matrix, padding with zero rows as needed. The [earlier squared mass test](the-squared-mass-of-cyclic-phases-on-a-sparse-sample.md#a-test-using-differences-of-exponents) has frequencies prescribed before the sample. Finding witnesses for (1) on a fraction $e^{-o(k)}$ would contradict the postulated small-measure sequence.

The bound has an equivalent geometric form. Fix $C,\tau,\alpha>0$. Outside an exponentially small exceptional set of samples there exists a **single subspace** of dimension at most $\alpha k$ within Euclidean distance $\tau$ of every centred character row of squared length at most $C$. Indeed greedily take such rows of distance greater than $\tau$ from the span of their predecessors until none remain. For $m$ selected rows the matrix padded with zeros has trace norm at least $m\tau$, by testing against the orthonormal rows obtained by Gram–Schmidt and padding these too. Apply the theorem with $\epsilon=\alpha\tau$. Conversely if such a subspace exists, projecting each row onto it gives trace norm at most $\sqrt{\alpha C}k$ for the projection and at most $\tau k$ for the residual, by rank and Frobenius norm. Both parameters may be taken arbitrarily small.

## Three binary readings

Suppose (1) is possible on a fraction $e^{-o(k)}$ on a subsequence. Some of these samples have subsets $J\subset K$ of size $k-o(k)$ and distributions on sign pairs $X_i=(a_i,b_i)$ at $i\in J$ with

~~~math
             \sum_{i\in J} (a_i+2b_i)\beta^i=0 .                   \tag{2}
~~~

For **every** choice of one reading per site from $a_i,b_i,a_i b_i$, every atom of the resulting word has probability at most $2^{-|J|}e^{o(k)}$.

To verify this, apply the [near-full return proof (3)](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#the-experiment-at-a-unit) with the two offers $\beta^i,3\beta^i$. Use the character angles of $(\beta^i,1)$ and $(3\beta^i,1)$ in the cosine slots. At the initial point the embedding count holds with a fixed coefficient factor three. In the two nonnegative products the multipliers are now $1,3,1\pm3$, all nonzero, so the coloured bound (4) applies unchanged. The interpolation uses only those products and the one-site probabilities. Thus for any fixed small $\eta,\lambda>0$, except with probability exponentially small in $k$, there are at least $\exp((2\ln2-\rho-\lambda)k)$ signed returns with at most $\eta k$ omissions.

On the same samples require the [simultaneous alphabet bound](the-largest-atom-after-choosing-local-polynomial-multipliers.md#changing-the-whole-alphabet) with any fixed positive tolerance. Every pair of distinct digits among $\pm1,\pm3$ has nonzero constant difference. The requirements can be met together with (1), sending the three tolerances to zero slowly along the subsequence. Keep a most frequent occupied set $J$, at cost $e^{o(k)}$, and choose a uniform remaining return. Write its digit uniquely as $a_i+2b_i$. Fixing any one reading leaves two distinct digit choices, so the alphabet bound gives at most $\exp((\ln2-\rho)|J|+o(k))$ words in a projection fibre. Dividing by the retained count proves the claim.

## A noisy observation and an exact inverse

From $X$ draw $Z$ independently at each site conditional on $X$. Choose one of the three readings uniformly, keep its value, and redraw the pair uniformly from the two compatible possibilities. For any fixed choices of readings the mass at each $Z$ is at most $4^{-|J|}e^{o(k)}$ by the projection bound. In particular the relative entropy of $Z$ with respect to uniform independent pairs is $o(k)$.

The one-site transition keeps the original pair with probability $1/2$ and gives each other pair with probability $1/6$. Thus on functions of a pair its operator is $f\mapsto(f+2\overline f)/3$, where the bar denotes uniform average. The inverse is $f\mapsto3f-2\overline f$.

Use radians in the next estimates. Let $B$ be a real matrix with $k$ rows, two columns per site in $J$, and row norms at most a fixed $D$. Write $u_{js}\in\mathbb R^2$ for a row's two coefficients at site $s$. For phases $y_j\in\mathbb R$ put

~~~math
   f(x)=\sum_{j=1}^k\cos((Bx)_j+y_j),\qquad
   G(z)=\Re\sum_{j=1}^k e^{iy_j}
       \prod_{s\in J}\left(3e^{i u_{js}\cdot z_s}
                        -2\cos(u_{js,1})\cos(u_{js,2})\right).
~~~

The inverse identity gives $\mathbb E(G(Z)\mid X)=f(X)$. For uniform independent pairs $U$, $\mathbb E G(U)=\mathbb E f(U)$. We claim that for any distribution of $Z$ of relative entropy $D_0$ from $U$,

~~~math
         |\mathbb E G(Z)-\mathbb E G(U)|
                   \ll_D \|B\|_{\rm op}\sqrt{kD_0}.                \tag{3}
~~~

### A concentration calculation

For $|u|\le D$ and a sign pair $z$ the one-site factor equals $e^{3i u\cdot z}(1+r_u(z))$ with $|r_u(z)|\ll_D |u|^2$ by Taylor expansion. Thus each entire complex product including its initial phase, denoted by $P_j(z)$, has modulus $O_D(1)$. If $z^{(l)}$ reverses bit $l$ in site $s$, then

~~~math
       P_j(z^{(l)})-P_j(z)
           =-6i z_l B_{jl}P_j(z)+O_D(|u_{js}|^2).
~~~

This follows by changing the exponential and the one remainder factor, without dividing by the original factor. Summing the squared real differences over all bits gives

~~~math
                \sum_l |G(z^{(l)})-G(z)|^2
                          \ll_D k\|B\|_{\rm op}^2.                  \tag{4}
~~~

Indeed the leading term is bounded using the operator norm of the transpose on the vector of imaginary parts of the $P_j$. For the errors, $`\max_s\sum_j |u_{js}|^2\le2\|B\|_{\rm op}^2`$ and $\sum_{js}|u_{js}|^2\le kD^2$.

For a positive function $W$ on the uniform bits let $\mathrm{Ent}(W)=\mathbb E(W\ln W)-(\mathbb E W)\ln\mathbb E W$. This is bounded by the sum of the expected one-bit entropies with all other bits held fixed. After normalization to mean one this is the chain rule for relative entropy, conditioning each successive bit on all the other bits instead of just its predecessors. For one bit with values $a,b$ of $W$ the entropy is at most $(a-b)(\ln a-\ln b)/4$ by concavity of log. This is at most $(a+b)(\ln a-\ln b)^2/4$ by the mean value theorem. Using $W=\exp(tG)$ with (4) gives

~~~math
            \mathrm{Ent}(\exp(tG))\ll_D
                    t^2 k\|B\|_{\rm op}^2\,\mathbb E\exp(tG).
~~~

Divide by $t^2\mathbb E\exp(tG)$ and integrate the derivative of $t^{-1}\ln\mathbb E\exp(tG)$ from zero to $t>0$ for $G$ and $-G$. The centered log moment generating function is at most a constant times $`t^2 k\|B\|_{\rm op}^2`$. Jensen's inequality after changing measure gives an expectation difference at most $`D_0/t+O_D(t k\|B\|_{\rm op}^2)`$. Optimize to prove (3), with constant functions handled directly.

## Removing the large singular directions

The order $\mathbb Z[\beta]$ is a free abelian group of finite rank. Choose a character whose double is $\chi_j$ for each row, by choosing halves on an integral basis. Applying it to (2) gives

~~~math
                       B_0 X+y\in 2\pi\mathbb Z^k,
~~~

where the two entries at position $i$ in row $j$ of $B_0$ are $\pi A_{ji}$ and $\pi\langle 2 A_{ji}\rangle$. Indeed each actual coefficient differs from the indicated one by an integral multiple of $\pi$, whose product with a sign is constant modulo $2\pi$. Use the sum of these constants for $y_j$.

Every entry of $B_0$ has absolute value at most $\pi/2$, and the row norms are bounded by $D=\pi\sqrt{5C}$. Moreover $`\|B_0\|_*\ge c_0 k`$ for some $c_0>0$. The first columns contain $\pi A$ restricted to $J$, and the omitted columns have trace norm at most $\sqrt{k-|J|}\sqrt{Ck}=o(k)$ by Cauchy–Schwarz on singular values.

For a threshold $L>1$ split $B_0=B+R$ by retaining singular values at most $L$ in $B$. Both parts have row norms at most $D$, and

~~~math
               \|R\|_*\le D^2 k/L,\qquad
               \mathop{\mathrm{rank}} R\le D^2 k/L^2.
~~~

Remove from consideration columns in which any entry of $R$ exceeds $\pi/4$ in absolute value. There are $O_D(k/L^2)$ such columns. Indeed the length of the projection of each corresponding coordinate vector onto the row space of $R$ is at least $\pi/(4D)$, and the sum of all squared projection lengths is the rank. These columns of $B$ have trace norm $O_D(k/L)$ by the same rank and Frobenius estimate. Thus for every sufficiently large $L$, the remaining columns of $B$ have trace norm at least $c_0 k/2$, hence sum of squares at least $c_0^2 k/4$. All entries in the remaining columns have absolute value at most $3\pi/4$.

Consequently for **every** vector $v$ the function $f$ formed from $B$ and phases $v$ has

~~~math
                         \mathbb E f(U)\le(1-c_1)k                 \tag{5}
~~~

with $c_1>0$ independent of $L$ once sufficiently large. Indeed each row's expectation is at most the product of the absolute cosines of its entries. On $[-3\pi/4,3\pi/4]$ we have $|\cos t|\le e^{-c_2 t^2}$ for some $c_2>0$. If the squared sum in the remaining columns of a row is $b$, its loss from one is at least $1-e^{-c_2 b}\gg_D b$ since $b\le D^2$. Sum over rows.

Fix $0<\eta<\min(1,c_1/4)$. Cover all possible $RX$ by balls of radius $\eta\sqrt k$. If the singular values of $B_0$ are $\sigma_r$, one may use a cover of log size at most

~~~math
               E(L)=\sum_{\sigma_r>L}\ln(10\sigma_r/\eta).
~~~

In the image of the ball of radius $\sqrt{2k}$ choose a maximal $\eta\sqrt{k}$-separated set. The disjoint half-radius balls in its span lie in twice the ellipsoid, so volume comparison proves the bound, using only the nonzero axes of $R$.

There is a threshold with $L^2 E(L)/k$ arbitrarily small, within a **fixed bounded range** above the lower threshold for (5). Indeed

~~~math
             \sum_{j\ge1}\frac{4^j}{j}E(2^j)
                 \ll_\eta\sum_r\sigma_r^2\le D^2 k\,O_\eta(1).
~~~

For a single $\sigma>2$ sum $4^j/j$ through $\lfloor\log_2\sigma\rfloor$, getting $O(\sigma^2/\ln\sigma)$ by geometric growth. Multiply by $\ln(10\sigma/\eta)$. Now use divergence of $\sum 1/j$ over a sufficiently long fixed interval above the required lower threshold.

Choose such an $L$ and condition $X$ to a most probable ball with centre $v_0$. This costs at most $E(L)$ in negative log probability. The relative entropy of the resulting noisy $Z$ from uniform is at most $D_0=E(L)+o(k)$ by the original pointwise mass bound. With phases $y+v_0$, the corresponding $f(X)$ is at least $(1-\eta)k$ throughout the ball by (2) and Cauchy–Schwarz. But (3) and (5) give

~~~math
         (1-\eta)k\le\mathbb E G(Z)
            \le(1-c_1)k+O_D\left(L\sqrt{k(E(L)+o(k))}\right).
~~~

Because $L$ stays bounded and $L^2 E(L)/k$ can be made arbitrarily small, this is impossible. The theorem follows.

## Higher order offers

One can also replace $a_i+2b_i$ in (2) by $a_i+2(1-\beta)^m b_i$ for any fixed positive integer $m$. In the near-full return argument use the two multipliers $1\pm2(1-\beta)^m$, with their sums and differences nonzero. The four signed polynomial choices still have distinct constant coefficients. The same proof gives the trace norm obstruction for a two-column array of centred characters on $\beta^i$ and $2(1-\beta)^m\beta^i$, provided the combined squared row costs are bounded. This simultaneous version controls high differences even when the first columns alone carry little trace norm. Establishing the existence of a violating family of characters for small Salem numbers remains open.
