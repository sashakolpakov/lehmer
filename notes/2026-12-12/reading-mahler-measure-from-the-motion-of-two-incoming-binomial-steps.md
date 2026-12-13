# Reading Mahler measure from the motion of two incoming binomial steps

Let $A_n$ contain all ordinary subset sums of $1,x,\ldots,x^{n-1}$ including zero. For a positive integer $K$ let $B_{n,K}$ be the $K$-fold sum of $A_n-A_n$, so its digits run independently through all integers from $-K$ to $K$. Put $`B^*_{n,K}=B_{n,K}\setminus\{0\}`$. Define $J_n(K)$ to be the largest $1\le j<n-1$ for which
```math
 B^*_{n,K}\cap(1+x^j)B^*_{n,K}\cap(1+x^{j+1})B^*_{n,K}\ne\varnothing .
```
Use zero if no index qualifies. Choose any integer sequence $K=K(n)\to\infty$ with $\log K=o(n)$, for example $K=\lceil\log\log(n+3)\rceil$. For every fixed algebraic unit $x=\beta$ of infinite order,
```math
  \lim_{n\to\infty}
  \frac{\log(|B_{n,K^2}|/|B_{n,K}|)}
       {2(J_n(K^2)-J_n(K))}=\log M(\beta).
```
The denominator is positive for large $n$. At every sufficiently large degree-one prime reduction with $n=\lfloor\log_2 p\rfloor$, the same formula holds along the reducing primes when $2\log M(\beta)<\log 2$. The result applies to all signatures and uses no saturation hypothesis on the ordinary binary support.

In fact set $d=[\mathbb Q(\beta):\mathbb Q]$, $`u=\#\{\sigma:|\sigma\beta|=1\}`$ and $H=\log M(\beta)$. For all large $n$ and $K$ on the indicated sequence the estimates are
```math
 \begin{aligned}
  \log |B_{n,K}|&=nH+u\log n+d\log K+O_\beta(1),
  \\ 2J_n(K)&=n-1+(u\log n+d\log K)/H+O_\beta(1).
 \end{aligned}
```
The constants work for arbitrary $K$ above a source-dependent constant and $\log K=o(n)$. They need not be uniform as the field changes. The two-scale quotient cancels both the field degree and the contribution from neutral embeddings.

## The integral points supplied by bounded folding

Write $O=\mathbb Z[\beta]$ and $P$ for the minimal polynomial. In Minkowski space group the positions into full blocks of $d$ successive powers. For a single block starting at zero, the real span map from the $d$ real digits to the full space is invertible by the power basis. The image of the continuous digit cube $[-1,1]^d$ contains a product of real intervals and complex discs, all centered at zero with some common radius $c_\beta>0$. Multiplication by $\beta^{d a}$ scales each of these balls by $|\sigma\beta|^{d a}$. The continuous zonotope of all blocks consequently contains a product of radii $c_\beta\sum_{a<\lfloor n/d\rfloor}|\sigma\beta|^{da}$. The geometric sums are comparable to $R_v(n)=|\beta_v|^n,1,n$ at expanding, contracting and neutral places respectively. The direct triangle bound puts the whole zonotope in a product of radii $O_\beta(R_v(n))$.

For $`K\ge\|P\|_1+1`$, every order point $y$ in the zonotope with continuous digits of modulus at most $K/2$ already belongs to $B_{n,K}$. Represent $y$ by a polynomial $G\in\mathbb Z[T]$ of degree below $d$ using the integral power basis of the order. The continuous representation gives a real polynomial $F$ of degree below $n$ with all conjugate values prescribed by $y$. Consequently $F-G=P Q$ with $Q\in\mathbb R[T]$ and $\deg Q<n-d$, since the conjugates are distinct. Round each coefficient of $Q$ to the nearest integer to produce $Q_0$. The integral polynomial $G+P Q_0$ evaluates to $y$ and every coefficient differs from the corresponding digit of $F$ by at most $`\|P\|_1/2`$. Its width is still at most $n$.

Thus $B_{n,K}$ contains every order point in the box of radii $c K R_v(n)$ and lies in the box of radii $C K R_v(n)$ for fixed $c,C>0$. The volume scale is $K^d n^u e^{nH}$. The anisotropic lattice count for an order gives the cardinality estimate above. [Lattice counting in a scaled box](the-logarithmic-boundary-for-two-binomial-steps-into-one-endpoint.md#removing-a-progression-restriction-in-a-native-binary-window)

## Counting two simultaneous arrivals

For $i=j,j+1$ put $U_i=1+\beta^i$. The upper argument for the original binary intersection applies with every radius multiplied by $K$. For clarity, a target $t$ with both ordinary folded quotients supplies $z=t/(U_j U_{j+1})$ in the fixed fractional lattice $(1-\beta)^{-1}\mathcal O_{\mathbb Q(\beta)}$ because $U_{j+1}-\beta U_j=1-\beta$. Its expanding coordinate satisfies $|z_v|\ll K|\beta_v|^{n-2j-1}$ and its contracting coordinate is $O(K)$. At a neutral place the two tags cannot both be small, since the points $\beta_v^j,\beta_v^{j+1}$ on the circle have distance $|1-\beta_v|>0$. Use the quotient which retains the larger tag to obtain $|z_v|\ll Kn$. This puts the scalar in a box of volume scale
```math
               W=K^d n^u e^{(n-2j-1)H}.
```
Nonzero scalar norms are bounded below, so there is no such target when $W<c_1$ for a fixed constant. The number of targets is $O_\beta(1+W)$.

Conversely let $j\to\infty$ with $j+1\le(1-\epsilon)n$, for fixed $\epsilon>0$. Every nonzero $z\in O$ in a centered box of expanding radii $c_2 K|\beta_v|^{n-2j-1}$, contracting radii $c_2 K$, and neutral radii $c_2 Kn$ gives an admissible $t=zU_j U_{j+1}$. Choose $c_2$ sufficiently small, depending on $\beta,\epsilon$. The bounds on the tags put $t$ inside the inner order-point box of $B_{n,K}$ and put $t/U_i$ in that of $B_{n-i,K}\subseteq B_{n,K}$. On the neutral part $n-i\ge\epsilon n$ and each tag has modulus at most two. All these widths are large, so the integer rounding argument applies. The scalar box contains $\gg_{\beta,\epsilon}W$ nonzero order points once $W$ is above a sufficiently large constant.

The resulting empty and occupied ranges differ by only $O_\beta(1)$ in $j$ near $(n-1+(d\log K+u\log n)/H)/2$. This center is $n/2+o(n)$, so a fixed $\epsilon$ works for the lower estimate and also when $K$ is replaced by $K^2$. The earlier upper estimate applies for every larger admissible $j$. Taking differences of the two formulas gives the limiting ratio. The same argument for any fixed collection of $k$ distinct offsets gives a denominator $k$ times the movement of the corresponding boundary. [The simultaneous-quotient packing argument](the-logarithmic-boundary-for-two-binomial-steps-into-one-endpoint.md#the-upper-estimate-from-the-simultaneous-quotients)

At a degree-one reducing prime, the nonzero norm of a difference of any two endpoints or of a difference $t-U_i y$ is at most $\exp(2nH+O_\beta(\log n+\log K))$ at either scale. This lies below $p$ eventually in the claimed range. All endpoints and incidences therefore transfer simultaneously.

## A finite-group inequality that would suffice for the gap

At high-order marks in prime fields use the two finite quantities $J_n$ and $B_{n,K}$ directly, with $n=\lfloor\log_2 p\rfloor$ and any of the fixed choices of growing $K$ above. Lehmer's conjecture is equivalent to the existence of absolute $a,C>0$ such that at every sufficiently large prime and every mark of order above $p^{1/3}$, one has at least one of
```math
     |A_n|\ge e^{an},\qquad
     J_n(K^2)-J_n(K)\le C\log(|B_{n,K^2}|/|B_{n,K}|).
```
Under the conjecture the first alternative follows from the all-prime criterion. If the conjecture fails, choose a fixed nontorsion unit with $H<\min(a,(\log2)/2,1/(2C))$. It has arbitrarily large reducing primes with order above $p^{1/3}$. Its ordinary support has size at most $\exp(nH+O_\beta(\log n))$, and the limiting quotient of its two finite-group measurements rules out the second alternative. Proving this inequality at all the remaining high-order marks is open. [Ordinary support criterion and large-order reductions](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)

## A collision among short folded words gives uniformity in nearly linear degree

Take $K$ to be the ceiling of $\exp((\log n)\log\log n)$ and fix $\delta>0$. Uniformly for all nontorsion unit sources satisfying
```math
              d\le n/(\log n)^4,\qquad 2H\le \log 2-\delta ,
```
the two-scale ratio divided by $H$ is $1+O_\delta(1/\log\log n)$, natively and at every degree-one reducing prime of the specified width. The native estimate only needs $H\le\log2$. One collision among short sums of ordinary binary words supplies a bounded-coefficient polynomial for the integer rounding. The source degree can vary with the prime throughout this range.

For any nontorsion unit with $H\le\log2$ take $m=2d$ and $R=100d$. Use the sum of $R$ ordinary binary words of width $m$, i.e. digits $0,\ldots,R$. The digit endpoint box has product of radii at most $(mR)^d e^{mH}$. Distinct order points in this box are separated in scaled maximum norm by at least $((mR)^d e^{mH})^{-1/d}$. Packing bounds their number by $(3mR)^d e^{mH}\le(24dR)^d<(R+1)^{2d}$. A collision of two such digit words gives a nonzero integral polynomial $F_1=P Q$ of degree below $2d$, with $Q\in\mathbb Z[T]$ since $P$ is monic. Its vanishing is automatically simple at $\beta$ because $\deg F_1<2d$. Also $`\|F_1\|_1\le 200d^2`$.

The new inner boxes count order points after multiplying **all of them by the same nonzero $Q(\beta)$**. Let $\rho$ range over all conjugates, and let $L_\rho(T)=F_1(T)/(T-\rho)$. The coefficients of $L_\rho$ have modulus at most $`\|F_1\|_1`$. For $|\rho|\le1$ this follows by synthetic division from the highest coefficient, and for $|\rho|>1$ by division starting at the constant coefficient with powers of $\rho^{-1}$. Thus $`\|L_\rho\|_1\le m\|F_1\|_1`$. Each $L_\rho$ is divisible by $Q$, and $L_\rho(\rho)=P'(\rho)Q(\rho)$. For any conjugate-symmetric vector $(s_\rho)$ of moduli at most
```math
                 a_\rho=\frac{|P'(\rho)|}{d m\|F_1\|_1},
```
the real polynomial $\sum_\rho s_\rho L_\rho(T)/P'(\rho)$ has all digits bounded by one, is divisible by $Q$, and interpolates the values $Q(\rho)s_\rho$. In particular the size of $Q(\beta)$ incurs no volume loss in the variables $s_\rho$.

Set $b_\rho=a_\rho/(2\max(1,|\rho|)^m)$. Since $\prod_\rho|P'(\rho)|\ge1$ by the integer discriminant and $mH=O(d)$, one has
```math
                \prod_\rho b_\rho\ge \exp(-C d\log(2d)).
```
At every width $w\ge2m$ use the first and last $m$ sites with continuous digits bounded by $K/2$. The two interpolating polynomials and their sum are divisible by $Q$. They realize every $Q(\beta)s$ with $|s_\rho|\le K b_\rho\max(1,|\rho|)^w$ at every embedding. If $s\in O$, the order point $Q(\beta)s$ also has an integral polynomial representation $QG$ of degree below $m$, taking $\deg G<d$. The difference of the real and integral representations is divisible by both $Q$ and $P$ over the reals, and these two polynomials are coprime. Divide by $F_1=P Q$ and round the quotient coefficients. The resulting integral digits have modulus at most $K$ once $`K\ge\|F_1\|_1`$, with no increase of the width. This proves the inclusion in $B_{w,K}$ for every order point in the stated scalar box.

A symmetric product of real intervals and complex discs of product of radii $V$ contains at least $V e^{-O(d\log(2d))}$ order points. Indeed a translate of the box with half radii contains at least its volume divided by the order covolume in lattice points, by averaging. Subtract one of these to put the points in the original box. Hadamard applied to the Vandermonde matrix bounds the covolume above by $d^{d/2}e^{(d-1)H}$.

It follows that $\log |B_{n,K}|\ge nH+d\log K-O(d\log(2d))$ if $n\ge2m$. Multiplication by $Q(\beta)$ is injective on the scalar box. The triangle bound has radii $nK\max(1,|\rho|)^n$, giving the matching upper bound with error $O(d\log(2n))$ by the preceding packing argument. For the two-tag intersection, take nonzero $s\in O$ of moduli at most
```math
              (K b_\rho/4)\max(1,|\rho|)^{n-2j-1}.
```
Then $t=Q(\beta)s U_jU_{j+1}$ and both quotients belong to the appropriate folded sets of widths $n,n-j,n-j-1$ as long as $n-j-1\ge2m$. The scalar $s$ exists whenever $(n-2j-1)H+d\log K\ge C d\log(2d)$ by the symmetric-box count.

Conversely for any target write $z=t/(U_jU_{j+1})$. At an expanding embedding with $|\rho|^j\ge2$, both tags have modulus at least half their leading modulus. At an embedding with $|\rho|^j<1/2$, both tags have modulus at least $1/2$. In the remaining range use the larger tag in a quotient bound, since $\max(|1+\rho^j|,|1+\rho^{j+1}|)\ge |\rho|^j|1-\rho|/2$. Here $\max(1,|\rho|)^{2j+1}\le8$, using $|\rho|\le2$. In all cases the log of the product of local upper bounds on $|z|$ is at most
```math
    (n-2j-1)H+d\log K+O(d\log(2n))+
                     \sum_\rho\log^+(1/|1-\rho|).
```
The last sum is $O(d)$ since $|P(1)|\ge1$ and $\prod_\rho\max(1,|1-\rho|)\le 2^d e^H$. Also $|Nz|\ge1/|P(1)|\ge e^{-O(d)}$ by the fixed gcd argument for these tags, now with explicit degree dependence.

Put $E=\log(2d)+\log(2n)$. In the range $d=o(n)$, $E=o(\log K)$ and $d\log K=o(nH)$, these estimates give
```math
 \begin{aligned}
  \log |B_{n,K}|&=nH+d\log K+O(dE),
  \\ 2H J_n(K)&=nH+d\log K+O(dE).
 \end{aligned}
```
Indeed the lower location is $n/2+o(n)$, allowing the required quotient widths. Subtract at $K^2,K$ for a relative error $O(E/\log K)$ in the estimator. At the specified degree cutoff, Dobrowolski's theorem gives $H\gg (\log\log n/\log n)^3$ uniformly, using the eventual decrease of $\log\log d/\log d$ and the fixed-degree bounds at small $d$. Thus $d\log K=o(nH)$, and the claimed error follows. The finite transfer has norm logarithm at most $2nH+O(d\log(nK^2))$, eventually below $\log p$ under the stated margin. [Dobrowolski's degree-dependent lower bound](https://numdam.org/articles/10.24033/msmf.277/)

One may instead use polynomially many copies, $K=\lceil n^C\rceil$ with a sufficiently large fixed absolute $C$. In the same degree range the two-scale ratio is within a relative $O(1/C)$ of $H$, with an absolute implied constant. Indeed the preceding bounds require only $K\ge200d^2$, $d=o(n)$ and enough room for the transition. Their error terms are additive $O(d\log n)$ even when $\log K/\log n$ is fixed. Taking $C$ large makes both differenced main terms positive and gives the relative error.

## Uniform counts at one fold height and one predetermined step

In fact put $R_\rho(n)=\sum_{i=0}^{n-1}|\rho|^i$. Retaining these geometric sums gives absolute-error estimates that do not grow with $n$ at fixed degree. For every source with $H\le\log2$, every $n\ge4d$, every $K\ge200d^2$ and every $1\le j<n-1$, let $T_j$ be the nonzero two-tag intersection defining $J_n(K)$. One has, with absolute implied constants,
```math
 \begin{aligned}
 \log |B_{n,K}|&=d\log K+\sum_\rho\log R_\rho(n)+O(d\log(2d)),
 \\ \log(1+|T_j|)&=\left[\log |B_{n,K}|-(2j+1)H\right]_++O(d\log(2d)),
 \\ 2H J_n(K)&=\min(2nH,\log |B_{n,K}|)+O(d\log(2d)).
 \end{aligned}
```
Here $[s]_+=\max(s,0)$. The cutoff in the last formula allows either end behavior of the index window.

To prove the lower bounds use all disjoint $m$-site blocks with $m=2d$ in the preceding $Q$-divisible interpolation. For $t>0$,
```math
         \sum_{a<\lfloor n/m\rfloor}t^{ma}
          \ge \frac{\sum_{i\lt n}t^i}{2m\max(1,t)^{2m}} .
```
Group each whole block by its first index, and charge the remaining fewer than $m$ sites to the start of the last whole block. Thus for $c_\rho=a_\rho/(4m\max(1,|\rho|)^{2m})$, every order point $s$ in the box of radii $K c_\rho R_\rho(n)$ satisfies $Q(\beta)s\in B_{n,K}$ by the same rounding. The product of the $c_\rho$ is at least $e^{-O(d\log(2d))}$. The opposite inclusion for $B_{n,K}$ itself has radii $K R_\rho(n)$ by the triangle inequality. The lattice count gives the first formula. For the intersection take all nonzero $s\in O$ with radii
```math
             \frac{K c_\rho R_\rho(n)}{4\max(1,|\rho|)^{2j+1}}.
```
Multiplication by either single tag or by their product puts these values in the scalar box for the **same width $n$**, with $Q(\beta)$ applied to each resulting value. Let $L=d\log K+\sum_\rho\log R_\rho(n)-(2j+1)H$. The symmetric-box bound counts at least $e^{L-O(d\log(2d))}-1$ nonzero scalars. In particular the intersection is nonempty when $L>C d\log(2d)$.

The three cases for the upper tag estimate give local scalar bounds $C K R_\rho(n)\max(1,|\rho|)^{-(2j+1)}/\min(1,|1-\rho|)$. Multiplying $z=t/(U_jU_{j+1})$ by $1-\beta$ puts it in the maximal order. The product of the extra factors $|1-\rho|/\min(1,|1-\rho|)$ is at most $2^d e^H$. The scaled integral points have spacing at least the inverse $`d`$th root of the box's product of radii, proving $\log(1+|T_j|)\le[L]_++O(d)$ by packing. Nonzero points require $L\ge-O(d)$. The lower and upper bounds give the second formula. Rounding the upper and lower transition indices and truncating at $n-2$ gives the third, also when the lower volume test does not reach index one.

For an application directly at a single prime take $K=200n^2$ and the **fixed index** $j=\lfloor n/4\rfloor$. Uniformly under $d\le n/(\log n)^4$ and $2H\le\log2-\delta$, the ratio
```math
                  \frac{1}{2j+1}\log\frac{|B_{n,K}|}{|T_j|}
```
is $H(1+O((\log\log n)^{-3}))$, natively and at every degree-one reducing prime of natural width. Indeed $\sum_\rho\log R_\rho(n)\ge(n-1)H$, so that the overlap has exponentially large volume on the scale $nH$. Now $d\log(2d)/(nH)=O((\log\log n)^{-3})$ by the same degree-dependent lower bound. The single-index formula and finite transfer give the assertion. This uses one polynomial fold height and the surviving fraction of a single specified intersection.
