# Independently varying the ordinary and powered readings of one binary word

Let $\beta>1$ be a fixed Salem number, $h=\log\beta$, and $J=\{1,\ldots,t\}$. For a length-$n$ binary polynomial $W$, the readings are $(W(\beta^j))_{j\in J}$. Suppose
\[
                    t^2(1-\beta^{-2})<1/4.
\]
There is a set $U$ of ordinary values and a set $V$ of tuples of powered values such that **every** $(u,v)\in U\times V$ occurs on one original length-$n$ word. Their sizes satisfy
\[
 \log |U|=nh+O_{\beta,t}(\log(2n)),\qquad
 \log |V|=nh\sum_{j=2}^t j+O_{\beta,t}(\log(2n)).
\]
In particular the same list $V$ works at every ordinary endpoint in $U$. The statement also holds in the additive prime field at every sufficiently large reducing prime $p$, for every root $y$ of the minimal polynomial of $\beta$ and $n=\lfloor\log_2p\rfloor$. The criterion allows $t=\lfloor c/\sqrt h\rfloor$ for each fixed $0<c<1/\sqrt8$ as $h\to0$. The size errors above concern each fixed source and packet.

## Partitioning the readings into independently variable groups

More generally, partition $J$ into $k$ nonempty groups $I_0,\ldots,I_{k-1}$ and suppose $t^2(1-\beta^{-k})<1/4$. For each group there is a list $U_b$ of tuples such that the full Cartesian product $\prod_b U_b$ occurs, with
\[
                  \log |U_b|=nh\sum_{j\in I_b}j+O_{\beta,t}(\log(2n)).
\]
Thus all $t$ coordinates can vary independently at their full individual exponential rates when $t^2(1-\beta^{-t})<1/4$.

Assign the bits at positions $b+ki<n$ to group $I_b$. Write $m_b$ for their number, so $k m_b=n+O(k)$. On this lane the unshifted $t$ readings have at least $\exp(km_b h\sum_{j\in J}j)$ joint values by the real simultaneous-digit theorem at base $\beta^k$. For a single reading at base $\gamma=\beta^{kj}$ there are at most $C_{\beta,k,j}(2m_b)^{d-2}\gamma^{m_b}$ values, where $d=\deg\beta$. Indeed $\gamma$ has one expanding embedding, one contracting embedding and at most $d-2$ unit-circle embeddings. Distinct binary sums differ by a nonzero algebraic integer. The norm gives real separation at least $c_{\beta,k,j}(2m_b)^{-(d-2)}$, since the contracting difference is bounded and each unit-circle difference is at most $m_b$. The real sums lie in an interval of length $O_\gamma(\gamma^{m_b})$. [Simultaneous-digit bound, equation (1)](when-the-first-power-readings-attain-the-triangular-growth-rate.md#rounding-simultaneous-real-power-sums)

Divide the joint lower bound by the product of these scalar upper bounds over $j\notin I_b$. There is a fiber on the lane with all complementary readings fixed and at least
\[
 (2m_b)^{-O_{\beta,t}(1)}\exp\!\left(km_b h\sum_{j\in I_b}j\right)
\]
distinct tuples on $I_b$. Choose such a fiber separately on each lane. Restore its physical shift by multiplying coordinate $j$ by $\beta^{bj}$. When the chosen lane words are added, each group of coordinates is the freely chosen tuple of its own lane plus fixed contributions from every other lane. This produces the entire claimed product on the original sites. The one-coordinate upper bounds over the original window give the other size inequality.

For prime reduction, any difference between two length-$n$ words at $\beta^j$ has absolute norm at most $C_{\beta,j}(2n)^{d-2}\beta^{jn}$. The hypothesis for $k\ge1$ implies $jh\le th\le -t\log(1-1/(4t^2))/k<\log 2$. Hence every nonzero difference has norm below $p$ for all sufficiently large $p$. Reduction preserves the individual coordinate partitions and the whole Cartesian product.

## A finite-group version and its limitation

For any $y\ne0$ in a prime field, put $K=|S_n(y)|$, where $S_n(y)$ is the ordinary support. Let $L_b$ count the unshifted joint readings of the $m_b$ lane bits at $y^k$. For every partition as above there is a Cartesian product in the original joint support with
\[
                  |U_b|\ \ge\ L_b\,K^{-\sum_{j\notin I_b}j}.
\]
In fact the $j$th *shifted* lane reading fits into an ordinary polynomial of width $jn$ at $y$. Splitting it into $j$ blocks of width $n$ bounds its cardinality by $K^j$. Division by the complementary projection and independent assembly finish the argument, without restrictions on the characteristic or $t$. The theorem for fixed Salem sources realizes rectangular products whose ordinary list has exponent $h$ even at $t$ of order $h^{-1/2}$. Consequently the availability of a common list of powered values of full triangular exponential rate, by itself, gives no improvement over the existing $h$ scale in these fixed-source estimates.

At Lehmer's actual number $\tau$, take the positive pair $(\tau,\tau^2)$ and write $h=\log\tau$. Its two unshifted parity lanes read $(\tau^2,\tau^4)$, which jointly distinguish every binary word by the interval certificate for this pair. Thus $L_b=2^{m_b}$. Using the native upper bounds on the complementary parity reading gives a common rectangle with
\[
 \log|U|\ge n\left(\tfrac12\log 2-2h\right)-O(\log(2n)),\qquad
 \log|V|\ge n\left(\tfrac12\log 2-h\right)-O(\log(2n)).
\]
Both coefficients are positive since $\tau^4<2$. The same argument works for $(\tau,-\tau^2)$ because squaring removes the sign on each unshifted lane. Both statements hold at all sufficiently large reducing primes by the scalar norm test, since $\tau^2<2$. These concrete rates use the lane injection independently of the smallness condition for the full-rate theorem. [Exact separation of the pair of readings at powers two and four](how-many-subcritical-power-readings-recover-every-binary-word.md#exactly-which-subcritical-readings-decode-lehmers-number)

For the positive pair, the full-rate rectangular conclusion $\log|U|=nh+O(\log(2n))$, $\log|V|=2nh+O(\log(2n))$ extends to every fixed Salem $\beta$ with $\beta\le\sqrt{20/17}$. The full positive-pair bound at $x=\beta^2$ gives $L_b\ge \beta^{6m_b}$ on each parity lane, so the same proof applies directly. [All-width positive-pair bound](the-positive-first-and-second-readings-at-lehmers-number-have-full-growth.md#the-full-real-interval)

Requiring a common powered list at *every* ordinary value already fails in the native positive-real model. More quantitatively, fix $0<\delta<1$ and let $m=\lfloor\delta n\rfloor$. The $\exp(mh+O_{\beta}(\log(2m)))$ ordinary endpoints from the first $m$ bits lie below $\beta^m/(\beta-1)$. Positivity forces every representation of any such endpoint to have all positions above $m+O_\beta(1)$ equal to zero. Consequently each of these endpoints has at most $\exp(mh\sum_{j=2}^t j+O_{\beta,t}(\log(2n)))$ powered completions. The separation estimate transfers this obstruction to the same prime reductions. At the endpoint zero there is exactly one completion.
