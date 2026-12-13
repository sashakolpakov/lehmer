# How many distinct Salem conjugates give nearly full subset-sum support at one prime

Fix a Salem number $1<\beta<2$ of degree $d$, let $L$ be the splitting field of its minimal polynomial, and write $h=\log_2\beta$. For every rational prime $p$ splitting completely in $L$, choose a prime of $L$ above $p$. This reduces the $d$ conjugates to $d$ distinct prime multipliers outside finitely many discriminant primes. For any $s$ distinct conjugates use $y_1,\ldots,y_s$ for their reductions and define the ordinary sumset
```math
 A= S_n(y_1)+\cdots+S_n(y_s),\qquad
 S_n(y)=\left\{\sum_{j=0}^{n-1}e_j y^j:e_j\in\{0,1\}\right\},
 \qquad n=\lfloor\log_2p\rfloor .
```
The $s$ words have independent choices of digits. On a relative-density-one subset of these split primes, simultaneously over every selection and reduction place,
```math
                \frac{\ln |A|}{\ln p}=\min(1,s h)+o_\beta(1).            \tag{1}
```
At $s h<1$, every relation among the $s$ signed words at their indicated prime multipliers is an exact equality in the common number field. At $s h>1$, for **any** prescribed $\omega(p)\to\infty$, on such a relative-density-one set one has
```math
             |A|\gg_\beta \frac{p}{(\ln p)\omega(p)} .                   \tag{2}
```
At these primes each selected multiplier can simultaneously be required to have multiplicative order greater than $p^{1/3}$. These are positive-density sets among all primes. In particular for Lehmer's degree-ten Salem number $\tau=1.176280818\ldots$, **any four distinct conjugate multipliers** attain exponent $4\log_2\tau=0.936930\ldots$, whereas **any five** attain (2). Reciprocal pairs are allowed. The five supports here are the ordinary power sums formed at five different multipliers, with unit scalar on every summand.

## Keeping the words independent at a single expanding real place

For each chosen conjugate $\alpha_i$, select an automorphism $\sigma_i$ of the splitting field taking $\alpha_i$ to $\beta$. Every other selected conjugate then maps either to the contracting root or to a unit-circle root. For every signed polynomial $W$ on the original $n$ sites, $|W(\sigma_i\alpha_j)|\le n$ when $i\ne j$. Thus in any native coincidence of two sums the corresponding individual differences satisfy $|W_i(\beta)|\le(s-1)n$ for every $i$.

On the positive real line the ordinary width-$`n`$ endpoint values at $\beta$ span the interval from zero to $(\beta^n-1)/(\beta-1)$ with successive gaps at most one. Indeed the step from $j$ to $j+1$ adjoins the $\beta^j$-translate of the old set. Its lowest point is at most one above the old highest point since $1<\beta<2$. The induction starts with the one-bit set. Select greedily a family $\mathcal F$ of binary words with successive real evaluations more than $sn$ apart. The gaps between successive selections are at most $sn+1$, hence $|\mathcal F|\gg_\beta\beta^n/(sn+1)$ at large widths. No two sums $\sum_i F_i(\alpha_i)$ with $F_i\in\mathcal F$ coincide, by the preceding expanding-place estimate.

The number of all native endpoint tuples or signed difference tuples is at most $O_\beta(n^{sd}\beta^{sn})$. For one polynomial, each evaluation at the expanding place is $O_\beta(\beta^n)$, at the contracting place $O_\beta(1)$, and at the remaining places $O(n)$. Count algebraic integers in the resulting embedded box by adding a bounded fundamental cell of the fixed ring of integers. Thus the entire native sumset has cardinality between $(c_\beta\beta^n/n)^s$ and $O_\beta(n^{sd}\beta^{sn})$.

## Prime transfer at both sides of the threshold

In the dyad $X=2^n\le p<2X$, the logarithm of the absolute field norm of each nonzero native joint signed difference is $O_\beta(n)$, since every image is $O_\beta(s n\beta^n)$ and the splitting field is fixed. It has at most $O_\beta(1)$ prime divisors in the dyad. Union over the native difference tuples therefore costs $O_\beta(n^{sd}\beta^{sn})$ primes. When $s h<1$ this is $o(X/\ln X)$ and proves exact transfer, including at all places and selections by a finite union. On each surviving prime $|A|$ equals the number of native sums. A check at a shorter width $\lfloor(1-\eta)n\rfloor$ gives the lower exponent $1-\eta$ at $s h=1$, for each fixed $\eta>0$. In fact the following weighted argument also gives the equality case directly without a diagonal choice.

Use the uniform distribution on the native tuples from $\mathcal F^s$. Their sums are distinct. Reduce at one chosen place for each split prime and call the reduced collision probability $u_p$. If $N=|\mathcal F|^s$, then $u_p\ge1/N$, and
```math
                 \sum_{X\le p<2X\ {\rm split}}(u_p-1/N)\ll_\beta1 .     \tag{3}
```
Indeed two different native tuples have distinct native sums, and their difference can vanish at some place above at most $O_\beta(1)$ dyadic primes by the norm bound. Average this statement over the two independently sampled tuples. The same bound holds for the sum of the maximum excess over the finitely many selections and places, by summing their bounds (equivalently count a prime whenever any conjugate norm vanishes). For any $w_X\to\infty$, Markov's inequality excludes at most $O_\beta(X/(w_X\ln X))$ primes before $u_p\le N^{-1}+w_X\ln X/X$ holds. Cauchy–Schwarz gives $|A|\ge1/u_p$. If $sh>1$, then $N/X$ grows exponentially in $n$. If $sh=1$, $N\gg_\beta X/n^s$. These prove (1) and (2), using the dyadic infimum of the prescribed $\omega$ (and a monotone minorant if necessary).

Chebotarev gives a fixed positive asymptotic proportion of split primes in each dyad. Those having a conjugate reduction of order at most $(2X)^{1/3}$ divide the product of the rational norms of $\beta^j-1$ for $1\le j\le (2X)^{1/3}$. Its logarithm is $O_\beta(X^{2/3})$, and discarding these primes changes none of the relative-density statements.

## Small common phase windows have a sharp transition

Fix a real $a>0$. Use the frequency window
```math
   D_p(a)=\{\xi\in\mathbb F_p:\max_{i,j}\|\xi y_i^j/p\|\le n^{-a}\},
                    \qquad 1\le i\le s,\quad 0\le j\lt n .
```
For $a>1$ and $sh<1$, its size on the primes of (1) is
```math
                          |D_p(a)|=p^{1-sh+o_\beta(1)}.                 \tag{4}
```
For $sh>1$ and every fixed $a>2$ there is only the zero frequency on a relative-density-one set of the split primes. Both statements include reciprocal pairs of distinct conjugates.

For the lower bound in (4), consider the first $d$ real phase sites at each of the $s$ conjugates. Their simultaneous lifts are the lattice $\mathbb Z^{sd}+\mathbb Z v/p$, with one modular power vector $v=(y_i^j)_{i,0\le j<d}$ and determinant $1/p$. In each block use the real Vandermonde change of coordinates to recurrence amplitudes, multiplying the expanding amplitude by $\beta^{n-1}$. The transformed determinant is $c_{\beta,s}\beta^{s(n-1)}/p$. A cube about zero of half-width $c_\beta n^{-a}$ then keeps every one of the $n$ real sites within $n^{-a}$ of zero. It contains at least its half-sized volume divided by the lattice determinant: average the occupancy of a translate of the half-sized cube and subtract one of its occupants. The resulting lattice points all give different frequencies since their initial coordinates are centered. This gives $|D_p(a)|\gg_{\beta,s} p\beta^{-s(n-1)} n^{-asd}$, even where the joint native fields have an intersection.

For the matching upper bound, each $\xi\in D_p(a)$ has phase on every $z\in A$ of magnitude at most $2\pi s n^{1-a}=o(1)$ modulo $2\pi$. Hence the normalized exponential sum on $A$ has magnitude at least $1-o(1)$ at all these frequencies. Parseval gives $|D_p(a)|\le(1+o(1))p/|A|$, proving (4). For the supercritical claim choose $w_X$ tending to infinity more slowly than $n^{a-2}$. If $0\ne\xi\in D_p(a)$, the injective image $\xi A/p$ lies in a circular interval of length at most $s n^{1-a}$: the interval between the sums of the negative centered coordinates and the positive centered coordinates contains every binary phase. It can hold at most $1+p s n^{1-a}$ distinct residues, contradicting (2) for sufficiently large $n$.

Thus five unscaled conjugate lists for $\tau$ rule out every nonzero common frequency at any fixed resolution $n^{-2-\eta}$, whereas four lists admit $p^{0.0630699\ldots+o(1)}$ frequencies even at arbitrarily fine fixed inverse-polynomial resolution. The individual supports in (1) can still have arbitrarily small positive exponents if Salem numbers approach one. No uniform positive exponent for a single high-order multiplier follows from the threshold for a fixed source.

## Supercritical lists force many integer carries at every nonzero frequency

In fact the exclusion holds at a **fixed** phase radius, with many violations. Write $P(T)=\sum_{v=0}^d P_vT^v$ for the minimal polynomial. For $\xi\in\mathbb F_p$ write $x_{i,j}$ for the centered real representative of $\xi y_i^j/p$. Each
```math
                        k_{i,j}=\sum_{v=0}^d P_v x_{i,j+v}
```
is an integer for $0\le j<n-d$. If $s\log_2\beta>1$, there is $c>0$ depending on the fixed source and $s$, such that outside $O_\beta(X e^{-c\sqrt{\ln X}})$ primes on a dyad $[X,2X)$, every split prime and every nonzero frequency satisfy
```math
             \#\{(i,j):k_{i,j}\ne0\}\ge c\sqrt n,\qquad
             \sum_{i,j}x_{i,j}^2\ge c\sqrt n.                            \tag{5}
```
Consequently in each nonzero mode, the actual Fourier coefficient of the sum of the $s$ independent ordinary fair binary words has magnitude at most $e^{-c\sqrt n}$. This holds for **any five** distinct conjugate reductions of Lehmer's number. One can include all eligible selections and places in the same exceptional set. The conclusion applies to any common interval of width $N=\lfloor t n\rfloor$ in place of $n$ when $t>0$ is fixed and $s t\log_2\beta>1$, starting each channel at site zero. Even after shifting each channel's start by a prescribed nonnegative integer $l_i=O_\beta(n)$, the proof works when the expanding-place separation for that shift is maintained as specified below.

Here are the details at the original width. Write $H=s\ln\beta-\ln2>0$. Split each lane into $q=\lfloor\theta\sqrt n\rfloor$ consecutive blocks of lengths differing by at most one, with $\theta>0$ small in terms of $H,d,s$. A block is clean if all recurrence windows fully contained in it have zero carry. On a clean block of length $b$, write its tape relative to the first site as $x_t=\sum_\lambda z_\lambda\lambda^t$. Inverting the fixed Vandermonde matrix at the first and last $d$ sites gives $|z_\lambda|\ll_\beta1$ at roots of modulus at most one and $|z_\beta|\beta^{b-1}\ll_\beta1$. Every site is centered, so these bounds hold without any further phase assumption.

Fix any pattern of at most $\delta q$ bad blocks across the $s$ lanes. Altogether they contain at most $\delta q\lceil n/q\rceil$ sites. In each lane begin with the family $\mathcal F$ separated by $sn$ in its real reading. Fix the digits in its discarded sites to one common pattern retaining the largest possible subfamily, then remove those fixed digits. This costs at most $2$ per discarded site across the product of the lane families. The retained words in each lane still have their real readings separated by more than $sn$. Consequently all joint native endpoint tuples still have distinct sums.

On each retained block consider the normalized root evaluations of its ordinary polynomial $G$ in local positions. Use $\beta^{-(b-1)}G(\beta)$ at the expanding root, $G(\beta^{-1})$ at the contracting root and real and imaginary parts at all the neutral pairs. They lie in a box of side at most $C_\beta n$. Partition each real coordinate into intervals of length $\eta=e^{-Bq}$, where $B>s\ln2+2$ is fixed. Keep one joint choice of bins containing the largest number of tuples, across all retained blocks and all coordinates. There are at most $(C_\beta n/\eta)^{d s q}$ choices. The resulting number $N$ of distinct native sums therefore satisfies
```math
 \ln N\ge s n\ln\beta-O_\beta(\ln n)-\delta q\lceil n/q\rceil\ln2
                -d s q\ln(C_\beta n)-B d s q^2.
```
Choose $\delta$ and then $\theta$ sufficiently small in terms of the fixed positive margin $H$. For every allowed pattern this gives $N\ge X^{1+c_0}$ for some $c_0>0$ at large $X=2^n$. The family selected for each pattern depends on the native words and width alone.

Suppose a split prime at this width has a nonzero frequency that realizes the pattern, meaning every retained block obeys its real recurrence. The phase in turns on one retained block is the pairing $\sum_\lambda z_\lambda G(\lambda)$ with the reciprocal normalizations just used. The bounds on the amplitudes imply oscillation at most $C_\beta\eta$ among selected words of that block. The phases of all selected joint words therefore fit into an arc of length at most $C_\beta s q\eta$. Since multiplication by $\xi\ne0$ is injective, these $N$ native sums have at most $1+C_\beta p s q\eta$ distinct prime readings. Their uniform reduced collision probability is at least the reciprocal of that number.

For this fixed pattern, (3) applies to the uniform distribution on the $N$ distinct native sums. Since $N\ge X^{1+c_0}$ and $X q\eta\to\infty$, each such prime contributes $\gg_\beta (X q\eta)^{-1}$ in excess of its native collision probability. The pattern can therefore occur at $O_\beta(Xq\eta)$ dyadic primes. There are at most $2^{s q}$ patterns and finitely many root selections, giving $O_\beta(Xe^{-c\sqrt n})$ exceptional primes. Fewer than $\delta q$ nonzero carries would have given such a pattern, proving the first part of (5). Each carry uses at least one phase of size $`1/\|P\|_1`$ or larger, and a site enters at most $d+1$ carries. Equivalently, discrete convolution gives $`\sum k_{i,j}^2\le\|P\|_1^2\sum x_{i,j}^2`$. This proves the second part. Finally the fair binary magnitude is $\prod_{i,j}|\cos(\pi x_{i,j})|\le\exp[-(\pi^2/2)\sum_{i,j}x_{i,j}^2]$.

For a shorter common width $N=\lfloor t n\rfloor$ replace $n$ in the block construction by $N$. If lane $i$ starts at $l_i$, multiply its native readings by $\alpha_i^{l_i}$. At the place chosen for $i$ its real spacing has increased by $\beta^{l_i}\ge1$, while all other lane contributions at that place still have magnitude at most $N$. The old native separation therefore suffices. The norms of all nonzero differences still have logarithmic size $O_\beta(n)$ when the offsets and $t$ are bounded as stated. The same fixed-pattern sieve proves (5) with changed constants; it also permits a polynomial number of choices of offsets at each width.
