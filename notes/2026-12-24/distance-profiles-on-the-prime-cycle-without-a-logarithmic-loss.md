# Distance profiles on the prime cycle without a logarithmic loss

Let $C$ be a nonempty subset of $`\mathbb F_p^\times`$ for an odd prime $p$. For $m$ translation-invariant metrics on the additive group record the vector of integers $`\lfloor\log_2\rho_i(z,0)\rfloor`$ at each $z\in C$. Write $P$ for the number of vectors realized. For every integer $l\ge2$ we have

~~~math
               \boxed{\ln P\le \frac{\ln|lC|}{l}+m\ln(10l).}         \tag{1}
~~~

Here $lC$ is a sum of $l$ copies. The coefficient of $m\ln l$ matters. For example, when $`\ln|lC|\ll\ln|C|`$ at $`l=\lceil(\ln|C|)/m\rceil\ge2`$, the upper bound is $`m\ln((\ln|C|)/m)+O(m)`$. Below we match this within $O(m)$ by circle distances alone. One frequency sequence works for many choices of $m$ and all patterns of sufficiently small total cost.

## Inserting one distance bin at a time

Choose one representative per vector and sum their characters on the dual group with Haar probability. Call the sum $f$, put $q=2l$ and split $`f=\sum_b f_b`$ by the first distance bin. For $`g=\sum_{i<b}f_i`$ put $`F(t)=\|g+t f_b\|_q^2`$. Then

~~~math
              F''(t)\le 2(q-1)\|f_b\|_q^2 .
~~~

Indeed for $`u=g+t f_b`$ the second derivative of $`\int|u|^q`$ is at most $`q(q-1)\int|u|^{q-2}|f_b|^2`$. Take the power $2/q$, discard its nonpositive second derivative term and use Hölder. If $g=0$ this is immediate, and otherwise disjoint Fourier supports keep $u$ nonzero.

For $g\ne0$ the derivative at zero is

~~~math
             2\|g\|_q^{2-q}\mathop{\mathrm{Re}}\int f_b\bar g |g|^{q-2}.
~~~

Every surviving term of the integral is a signed zero sum with one element in bin $b$ and $q-1$ in smaller bins $`i_j`$. The triangle inequality gives $`1\le 2\sum_j2^{i_j-b}`$. Insert this weight into the expansion, whose surviving terms all count positively. Fixing one smaller position and its bin and applying Hölder to the corresponding integral gives

~~~math
           F'(0)\le4(q-1)\|f_b\|_q\sum_{i\lt b}2^{i-b}\|f_i\|_q.
~~~

Taylor's inequality summed over the occupied bins in increasing order now gives

~~~math
             \|f\|_q^2\le5(q-1)\sum_b\|f_b\|_q^2 ,
~~~

since $`\sum_{j\ge1}2^{-j}=1`$ and each cross product is bounded by the average of the two squares. Iterate through all $m$ metrics. The last sums are single characters, so $`\|f\|_q^2\le(10l)^mP`$. Cauchy–Schwarz on the coefficients of $f^l$ gives $`P^{2l}\le|lC|\|f\|_q^q`$, proving (1). This sharpens the [earlier moment argument](valuation-profiles-from-high-moments-of-sums.md#a-profile-bound-for-an-arbitrary-finite-set).

## Simultaneous density of prescribed distances

Take independent uniform $`a_1,a_2,\ldots\in\mathbb F_p^\times`$. We use the metrics with distances to zero $`\|a_i z/p\|`$, where the norm is distance to the nearest integer. For $`I\subseteq\{1,\ldots,M\}`$ of size $m\ge1$, integers $`k_i\ge1`$ of sum $K$, and arbitrary $`\theta_i\in\mathbb R/\mathbb Z`$, put

~~~math
       B=\left\{z:\ 2^{-k_i-1}\le\|a_i z/p-\theta_i\|<2^{-k_i}
                                  \quad(i\in I)\right\}.
~~~

At $\theta=0$ these are exactly the bins $`-k_i-1`$ on nonzero residues. Let $\mu$ range over probability laws with a common bound $`|\widehat\mu(r)|\le\Gamma(r)`$, where $`\widehat\mu(r)=\mathbb E_\mu e^{2\pi i rz/p}`$. Set

~~~math
       E=-\ln\left(p^{-1}\sum_r\Gamma(r)\right),\qquad
       B_0=K\ln 2+\ln\binom M m+\ln\binom{K-1}{m-1}
                   +2\ln(M+1)+4\ln(K+1).
~~~

Fix $`0<\eta\le1/4`$ and $T>0$. With probability at least $1-e^{-T}$, simultaneously for **all** the above choices including $M$ and $\mu$, we have

~~~math
      B_0+C_0m\ln(2/\eta)+T\le E
         \quad\Longrightarrow\quad
      \left|\ln\mu(B)+K\ln2\right|\le 4\eta m                       \tag{2}
~~~

for an absolute $`C_0`$.

To see this, each target on the circle is the union of two half-open arcs of length $`w=2^{-k_i-1}`$, up to endpoint conventions. Shorten or lengthen each arc by $\eta w$ at **each** end, then convolve with normalized interval measure of width $\eta w$ centered at zero. The sums for the two arcs minorize and majorize the target indicator respectively, including at the boundaries. Their means are $`(1\pm2\eta)2^{-k_i}`$. The sums of the absolute Fourier coefficients are $O(\eta^{-1/2})$ by Cauchy–Schwarz and Parseval on the two convolution factors.

In either product of these bounds, expand on the continuous torus and then sample at $`(a_i z/p)_{i\in I}`$. The zero frequency gives exactly the product of the means. For a multi-index nonzero modulo $p$, the linear combination of the $`a_i`$ has largest atom at most $1/(p-1)$, by conditioning on all but one. Thus the expectation of the corresponding $\Gamma$ is at most $2e^{-E}$. For a nonzero multi-index divisible by $p$ in every coordinate, its evaluation is constant and must be treated separately.

For one coordinate the total absolute mass on nonzero multiples of $p$ is $O(1/(\eta w p^2))$ by multiplying the interval coefficient bounds $`1/(\pi |r|)`$ and $`1/(\pi |r|\eta w)`$. Equivalently, the total contribution of the indices divisible by $p$, including zero, is the product of the individual grid means. Under the hypothesis in (2), $E\le\ln p$ implies $p w\ge 10/\eta$ in every coordinate for large enough $`C_0`$. Each grid mean therefore differs from its continuous mean by at most $`(\eta/4)2^{-k_i}`$. The grid products lie between $(1-9\eta/4)^m2^{-K}$ and $(1+9\eta/4)^m2^{-K}$.

The remaining error is bounded uniformly in the translations and laws by summing the absolute coefficients times $\Gamma$ at the linear combinations. Translations change only phases. For either product the expectation of this bound is at most $2(C/\sqrt\eta)^m e^{-E}$. By Markov's inequality, except with probability at most $(C'/\eta)^{C'm}2^K e^{-E}$, both errors are at most $(\eta/4)(1-9\eta/4)^m2^{-K}$. This implies (2), using $-\ln(1-9\eta/4)-\ln(1-\eta/4)\le4\eta$ on the indicated interval. Sum the failure probabilities over the two binomial counts in $`B_0`$, then over $M,K$ and $m\le K$, increasing $`C_0`$ if necessary.

For uniform measure on $C$, take $`\Gamma=|\widehat\mu|`$. Plancherel gives $`E\ge(\ln|C|)/2`$. For $`b=\ln|C|\to\infty`$, a single list of $\lfloor c b\rfloor$ frequencies therefore realizes **every** pattern on every nonempty subset of this list with $`\sum k_i\le c b`$, for some absolute $c>0$. Indeed both binomial logarithms are $O(cb)$ in this range. For $m\le cb$ this gives at least $\binom{\lfloor cb\rfloor}{m}$ profiles by summing over $K$. For larger $m$ we can retain $\Omega(b)$ independent two-bin choices by restricting to fewer coordinates.

In fact $O(b)$ frequencies suffice to distinguish every pair in $C$ except opposite elements, which agree for every translation-invariant metric. For $z\ne\pm w$ the mean square difference of $\cos(2\pi a z/p)$ and $\cos(2\pi a w/p)$ over nonzero $a$ equals $p/(p-1)$ by orthogonality. On bin agreement the square is at most one, since both cosines have the same sign. When also $`\|az/p\|<1/8`$ it is at most $(1-1/\sqrt2)^2$. The latter distance condition alone has probability at least $1/8$ for large $p$. As the square never exceeds four, disagreement has probability bounded below absolutely. Take independent samples and sum the failure probabilities over at most $e^{2b}$ pairs.

## Optimizing at ordinary binary sums

Take $`A=\sum_{i=0}^{n-1}\{0,x^i\}`$ for a nonzero multiplier, $`S=\ln|A|`$ and

~~~math
       D_h=((A-A)\cap x^{-h}(A-A))\setminus\{0\},\qquad b_h=\ln|D_h|.
~~~

At every prime, for $`C=D_0`$ and $Q=P^{1/m}$, digit expansion yields $`\ln|lC|\le2(1+\log_2 l)S`$. Taking $l=\max(2,\lceil(S/m)\ln(2+S/m)\rceil)$ in (1) gives

~~~math
                      Q\ll1+(S/m)\ln(2+S/m).                        \tag{3}
~~~

For a lower bound at every prime, use (2) on the difference of independent uniform draws from $A$. Its Fourier transform is nonnegative, so $E=S$ by inversion. At zero translations the event $B$ excludes zero, and every atom has mass at most $e^{-S}$. This gives at least $\exp(S-K\ln 2-4\eta m)$ witnesses in $`D_0`$ throughout the range of (2).

Now take [retained near-minimizers](valuation-profiles-from-high-moments-of-sums.md#products-at-different-shifts) with $s=S/n\to0$. Thus $n=2^j$, $p$ has $n$ bits, $`\mathop{\mathrm{ord}}_p x\ge n`$, and the minima $`s_j`$ of $s$ satisfy $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, with $`s\le(1+O(1/j))s_j`$. Write $d,H$ for the degree and log Mahler measure of the lift $\alpha$, $X=S-nH$, $`Y_h=S-hH`$. We use the [overlap estimates (6)](valuation-profiles-from-high-moments-of-sums.md#sizes-of-the-overlaps-and-of-their-repeated-sums), reducing the repeated sums back into the prime cycle. Uniformly for $0\le h\le n$,

~~~math
    H\sim s,\quad X\to\infty,\quad d=o(X),\quad d\ln n=o(S),\qquad
    b_h=Y_h+o(X),\quad \ln|lD_h|\le b_h+o(X)+O(d\ln(2l)).
~~~

For $`C=D_h`$, put $`b=b_h`$, $y=b/m$ and $z=d/m$. Taking $l=\max(2,\lceil y+z\ln(2+z)\rceil)$ bounds $z\ln(2l)/l$ absolutely, since $(\ln(2l))/l$ decreases for $l\ge2$. Consequently

~~~math
                  \boxed{Q\ll 1+b/m+(d/m)\ln(2+d/m).}               \tag{4}
~~~

In particular the largest possible $\ln P$ is $m\ln(b/m)+O(m)$ for $m\le b$ if $m\ge d$ or $d\ln(2+d/m)\ll b$. Even without those conditions it is $(1+o(1))m\ln(b/m)$ whenever $m=o(b)$, since the extra logarithm inside (4) costs at most $O(m\ln\ln(3+b/m))$. For $m\gtrsim b$ the order is $b$, using the trivial upper bound.

## Simultaneous lower bounds at every shift

One random sequence of frequencies works with probability tending to one for every $h$ at once. For fixed $\eta$, uniformly under $`B_0+C_0m\ln(2/\eta)\le(1-o(1))b_h`$ with a sufficiently slowly vanishing loss, we have

~~~math
               |D_h\cap B|\ge
                    \exp(b_h-K\ln 2-4\eta m-o(b_h)).                  \tag{5}
~~~

In particular every subset of the first $`\lfloor c b_h\rfloor`$ frequencies admits every pattern of total cost $`K\le c b_h`$ for the same absolute $c$ sufficiently small.

Indeed set $v=\lceil h/2\rceil$, $u=n-v$ and take first coordinates $`F_h`$ of a largest class in $`A_u^2`$ with $`x^v b_0-b_1`$ fixed, using the length-$`u`$ sumset. The [pair count](long-progressions-in-many-directions-in-the-original-binary-sums.md#what-survives-a-full-word-of-shifts) gives $`\ln|F_h|\ge Y_h+o(X)`$. Differences in $`F_h`$ belong to every $x^{-j}(A-A)$ for $0\le j\le h$ by shifting the first or second coordinate difference by at most $v$. For the law of the difference of two independent uniform draws from $`F_h`$, Fourier coefficients are nonnegative and $`E=\ln|F_h|`$ by inversion. Every atom is at most $e^{-E}$.

Group $`Y_h`$ in intervals $[(1+\delta)^r X,(1+\delta)^{r+1}X)$ for integers $r\ge0$. Apply (2) only at the largest shift in each nonempty interval with $T=\delta(1+\delta)^r X$. For fixed $\delta>0$ the failure probabilities sum to $o(1)$, so we can let $\delta$ tend to zero sufficiently slowly. These differences work for all smaller shifts in the same interval. Their log count in $B$ is at least $E-K\ln2-4\eta m$ by (2) and the atom bound. We have $`E\ge b_h-o(b_h)`$ throughout the interval. Leaving enough slack to cover this error, $T$ and an additional diverging margin allows deletion of zero and proves (5).

## Density for independent input bits

At the same retained inputs, (2) holds with $E=(1-o(1))S$ simultaneously for all laws of $`\sum_{i<n}\xi_i x^i`$ with independent bits of biases $`p_i`$ satisfying $`p_i(1-p_i)\ge a`$ for any fixed $`0<a\le1/4`$. Thus it controls actual probabilities inside the original binary cube. For example if $m\ln S=o(S)$, one can take $\eta=1/S$ and obtain probability $(1+o(1))2^{-K}$ for every prescription with $`B_0\le(1-\epsilon)S`$ for fixed $\epsilon>0$.

Indeed the absolute Fourier transforms are bounded by

~~~math
            \Gamma(r)=\exp\left(-a\sum_{i\lt n}(1-\cos(2\pi rx^i/p))\right).
~~~

Its average is the probability of return to zero for independent Poisson counts of mean $a$ at each position, each jump independently taking either sign with equal probability. More than $n$ total jumps have probability $e^{-\Omega(n)}$ by the exponential moment bound. With at most $n$ jumps a return lifts to an exact relation at $\alpha$, since a nonzero value would have log absolute norm at most $`nH+d\ln n<\ln p`$. Thus the average is at most $e^{-\Omega(n)}$ plus the lifted return probability. With the power-basis columns $`v_i`$ of $\alpha^i$, that probability is bounded above by

~~~math
      \int_{\mathbb T^d}\exp\left(-8a\sum_{i\lt n}\|v_i^{\mathsf T}y\|^2\right)dy
                    \le \exp(-n\Phi_{8a}(H)).
~~~

Here we used $`1-\cos(2\pi t)\ge8\|t\|^2`$, the [truncated Gaussian inequality](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) and the [charge bound for powers](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber). Since $`\Phi_{8a}(H)\sim H`$, we obtain $E\ge(1-o(1))S$. Fourier inversion gives $E\le S$ from the largest atom. The same frequency sequence can satisfy (5) and this conclusion by the union bound.

More generally for bits restricted to any nonempty set $J$ of positions the argument gives $`E\ge(1-o(1))|J|H`$. Indeed deleting earlier columns can only increase the remaining charges. If a column still lies in the preceding span, its quadratic form with the pseudoinverse is the least squared coefficient norm of a representation using preceding columns, so this follows by restricting the choices. A newly independent column has infinite charge. The same Poisson tail bound with cutoff $n$ is negligible uniformly. Thus (2) can cover any prescribed family of $\exp(o(S))$ masks of size at least a fixed positive fraction of $n$ at once, with a further $o(S)$ allowance for $T$.

## A growth test using only the prime cycle

For example fix $m=\lfloor\sqrt n\rfloor$. Let $`q_*`$ be the largest integer $q\ge0$ for which some $m$ frequencies realize all $`k_i\in\{1,\ldots,q\}`$ simultaneously on $`D_0`$ at zero translations. A bound $`m q_*\gg n`$ at one exact minimizer per sufficiently late retained length would give uniform exponential growth. Indeed if growth fails there are [retained minima tending to zero](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum), where (4) gives $`m q_*\ll m+S+d\ln n=o(n)`$. Conversely uniform exponential growth implies this test even at all eligible inputs by (2) on $`D_0`$, since $`|D_0|\ge |A|-1`$. The lower bounds here give total bin cost proportional to the observed log size. Reaching cost proportional to $n$ independently of that size remains open.
