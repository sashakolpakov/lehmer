# Reading the Mahler measure from two nearby progression lengths

Fix an odd prime $p$, a nonzero product $y$, $n=\lceil\log_2p\rceil$, and $K=2^{\lceil n/f\rceil}$ with $f\to\infty$ and $f\le n^{1/3}$. Keep the same radius $r=1/(2K)$ when varying the length. Let $T_m$ count ordered length-$m$ geometric progressions of distinct terms in the set of $z\in\mathbb F_p^\times$ for which $z$ and $y/z$ have centered residues of magnitude at most $rp$. A progression of length $m\ge n$ has a ratio $x$ whose narrow word recovers a monic irreducible nontorsion unit polynomial $P_x$. Write $d_x=\deg P_x$ and $H_x=\log M(P_x)$. All logarithms other than $\log_2$ are natural. [Recovery from one short-arc progression](counting-long-geometric-progressions-on-one-modular-hyperbola.md#how-many-ratios-occur)

Suppose $T_n\ge p^{1/2+\epsilon}$ for fixed $\epsilon>0$. At every sufficiently large such prime and all $C f\log(2f)\le s\le c_\epsilon n$,

$$
 T_{n+s}\ \ge\ (1-p^{-c'_\epsilon})\exp(c s/f)\,
                    T_n\left(\frac{T_n}{p}\right)^{s/n}.              \tag{A}
$$

Here $C,c>0$ are absolute. If $T_n=p^{1-\delta}$ along a sequence with $\delta\to0$, this holds through $s\le n/(8\delta)$, with error $1-O(e^{-c'\delta n})$ in place of $1-p^{-c'_\epsilon}$. In particular every prescribed product having $p^{1-o(1)}$ progressions at length $n$ still has $p^{1-o(1)}$ progressions at every length $n+s$ with $s=o(n/\delta)$. Truncation gives the same lower conclusion when $s<C f\log(2f)$. An upper bound $p^{1+o(1)}$ follows from the number of possible ratios at length $n$. The proof below combines a bound on the volume lost at each ratio with the count of recurrences of each degree.

To estimate the measure of individual progressions, take positive integer scales satisfying $f\log(2f)\ll s$, $s=o(W)$ and $W=o(n)$. Choose $m$ uniformly among the integers from $n+s$ to $n+W-s$ and then choose an actual progression uniformly among the $T_m$ progressions. Then

$$
 \mathbb E\left|H_x-\frac{1}{2s}\log\frac{T_m}{T_{m+s}}\right|
       \ll_\epsilon \frac{f\log(2f)}s+\frac{s}{W}.                    \tag{1}
$$

In particular take $W\gg f\log(2f)$ with $W/(f\log(2f))\to\infty$ and $s$ nearest to $\sqrt{Wf\log(2f)}$. The mean absolute error is $O_\epsilon(\sqrt{f\log(2f)/W})$. The observations use the same prime, product and aperture. For example $W=\lfloor n^{2/3}\rfloor$ gives error $O_\epsilon(n^{-1/6}\sqrt{\log n})$ throughout $f\le n^{1/3}$.

There is also an estimate at the prescribed length $n$ itself. Put

$$
 h_-(m)=\frac{1}{2s}\log\frac{T_{m-s}}{T_m},\qquad
 h_+(m)=\frac{1}{2s}\log\frac{T_m}{T_{m+s}} .
$$

For $m=n$, or any $n\le m\le n+W$, and any $t\ge0$, a fraction at most $O(e^{-2t}+p^{-c_\epsilon})$ of progressions at $m$ violate

$$
 h_+(m)-\frac{C d_x\log(2d_x)+t}{s}
      \ \le\ H_x\ \le\
 h_-(m)+\frac{\log\binom{d_x}{u_x}+t}{s},                            \tag{2}
$$

where $u_x$ counts all expanding conjugates with multiplicity and $C$ is absolute. Thus if the two observed slopes agree up to $\eta$, the measure of almost every progression at that length is determined up to $\eta+O((f\log(2f)+t)/s)$. The proof of (1) allows arbitrarily different measures to compete at any individual length.

## Projecting the two overlapping blocks

Let $P$ be a recovered recurrence of degree $d$ and let $A$ shift its real initial vector of length $d$ forward by one reading. Write $C_m$ for the symmetric convex body whose first $m$ readings have magnitude at most one, and $V_m$ for its volume in initial-value coordinates. For any real invariant splitting with $U$ a sum of conjugate eigenspaces and complementary space $S$, set $u=\dim_\mathbb R U$ and $H_U=\log|\det(A|_U)|$. For every $m\ge d$ and $s\ge0$,

$$
                V_{m+s}\le \binom d u\, e^{-sH_U}V_m.                 \tag{3}
$$

Indeed $C_{m+s}\subset C_m\cap A^{-s}C_m$. Project along $S$ onto $U$ by $\pi$. The projected intersection lies in $(A|_U)^{-s}\pi C_m$. In product coordinates the volume of each fiber is at most $\operatorname{vol}_S(C_m\cap S)$ by symmetry and the Brunn–Minkowski inequality. The product of this central section volume and $\operatorname{vol}_U(\pi C_m)$ is at most $\binom d u V_m$. To see the last inequality, let $\lambda$ be the gauge on $\pi C_m$. The fiber above any $z$ with $\lambda(z)<1$ contains a translate of $(1-\lambda(z))(C_m\cap S)$ by convexity. Integration over the projection gives the fraction $u\int_0^1 v^{u-1}(1-v)^{d-u}\,dv=1/\binom d u$ of the product. The endpoint dimensions follow directly. Choose volume coordinates on $S$ and $U$ with product equal to initial-value volume. This proves (3).

Taking $U$ to be the expanding space gives $H_U=H=\log M(P)$. A complementary lower bound follows from the known uniform bounds $(c/d)^d e^{-(j-1)H}\le V_j\le 4^d e^{-(j-d)H}$ and $H<\log 2$. Together they give

$$
    e^{-sH-Cd\log(2d)}\le V_{m+s}/V_m
            \le\binom d u e^{-sH}.                                     \tag{4}
$$

The projection argument applies separately to each conjugation-stable group of expanding roots. In particular the same upper bound with $H_U=\log|\det(A|_U)|$ controls an individual real conjugate at a cost of $\log d$, or a complex conjugate pair at a cost of $\log\binom d2$. [The block volume bounds, equation (5)](when-the-reciprocal-progression-count-agrees-with-its-mean.md#bounding-the-volume-by-the-first-and-last-blocks)

## Keeping the same ratios when the length changes

Let $b_{x,j}$ be the number of starts, including zero, whose first $j$ forward readings at $x$ have centered magnitude at most $rp$. Let $R_{x,j}$ be the contribution of $x$ to $T_j$. At any length $j=n+o(n)$ for a ratio marked by its original $P_x$, the lattice and smoothing estimates give

$$
 b_{x,j}=(1+o(1))p r^{d_x} V_j(P_x),\qquad
 R_{x,j}=(1+o(1))b_{x,j}^2/p
$$

if $b_{x,j}\ge p^{3/4+\eta}$ for fixed $\eta>0$ and $\operatorname{ord}_p x\ge j$. The first estimate also applies when its volume proxy exceeds this threshold. The errors are uniform. The lattice estimates hold at all $j\ge d_x$ since they use only the degree, the measure bound and the number of points or the volume. The smoothing uses the product $y x^{1-j}$ and is uniform over that product. These statements also apply for $j<n$ at a ratio recovered at length $n$. [Lattice approximation and hyperbola smoothing, equations (3) and (4)](when-the-reciprocal-progression-count-agrees-with-its-mean.md#equidistribution-on-every-hyperbola-at-a-fixed-ratio)

For $j\ge n$ every contributing ratio occurs among the original $e^{O(f)}$ active ratios and has $d_x=O(f)$. At each such ratio the coarse bound is $R_{x,j}\le e^{O(f)}(b_{x,j}^2/p+\sqrt p)$. Its doubling argument holds because all centered readings at twice the radius obey $P_x$ in dimension $d_x$. At $j=n$ some ratio contributes at least $T_n e^{-O(f)}$, so it has $b_{x,n}\ge p^{3/4+\epsilon/3}$ for large $p$. At any ratio with $b_{x,j}\ge p^{3/4+\epsilon/16}$ and $j\ge n$, the volume upper bound gives $H_x\le (1/4-\epsilon/20)\log2$ for sufficiently large $p$. Such a ratio has order exceeding $2n$. In fact for a conjugate $\alpha$ of $P_x$ and every $1\le i\le2n$, the nonzero integer $N(\alpha^i-1)$ has magnitude at most $2^{d_x}e^{iH_x}<p$. Reduction at $x$ therefore excludes $x^i=1$.

For the ratio selected at $n$, (4) shows that its volume proxy decreases by at most $\exp(O(W+s+f\log(2f)))=p^{o(1)}$ through length $n+W+s$. It therefore ensures $T_j\ge p^{1/2+\epsilon/2}$ for $n\le j\le n+W+s$. At each such $j$, ratios with $b_{x,j}<p^{3/4+\epsilon/16}$ account for at most $p^{1/2+\epsilon/8+o(1)}$ progressions by the coarse bound. Call the other ratios heavy at $j$.

Every heavy ratio at $m$ has $b_{x,m-s}\ge b_{x,m}$. Its volume proxy at $m+s$ still exceeds $p^{3/4+\epsilon/32}$ by (4), since $s+f\log(2f)=o(n)$. Hence the marked ratio contributes on the same hyperbola at all three lengths. Apply the lattice and smoothing estimates there, using the lower side of (4) forward and the upper side backward. With an absolute $C$ and uniform $o(1)$ this gives

$$
 \begin{aligned}
 R_{x,m+s}&\ge e^{-2sH_x-Cd_x\log(2d_x)}R_{x,m},\\
 R_{x,m}&\le(1+o(1))\binom{d_x}{u_x}^{2}e^{-2sH_x}R_{x,m-s}.
 \end{aligned}                                                        \tag{5}
$$

For a heavy ratio violating the lower inequality of (2), the first line bounds $R_{x,m}$ by $e^{2s h_+(m)-2t}R_{x,m+s}$, increasing $C$ in (2) as necessary. Sum over these ratios and use $e^{2s h_+(m)}T_{m+s}=T_m$. For a heavy ratio violating the other inequality, the second line gives $R_{x,m}\le(1+o(1))e^{-2s h_-(m)-2t}R_{x,m-s}$. Summing and then restoring the small contribution of light ratios proves (2). Replacing the expanding space by any specified conjugation-stable subset at each ratio gives the upper tail in (2) for $H_U$ with the corresponding binomial coefficient.

## A length extension at every large-count prime

For a heavy ratio at $n$ write $R=R_{x,n}$, $d=d_x$ and $H=H_x$. Its upper volume estimate gives

$$
                R/p\le \exp(-2nH-2d\log K+C_0d).
$$

If $s\le c_\epsilon n$ for sufficiently small $c_\epsilon$, its proxy at $n+s$ exceeds $p^{3/4+\epsilon/32}$ by the lower part of (4) and $H<\log2$. Its order exceeds $2n$ as above. Hence the forward persistence bound in (5) still holds. There are at most $e^{C_1d}$ marked ratios per degree by the bounded-Mahler polynomial count, including the number of roots per polynomial. Choose $C_2$ absolute so the weights $\omega_x=e^{-C_2d_x}$ over active ratios sum to at most one. [Degree count and the per-ratio upper bound](when-the-reciprocal-progression-count-agrees-with-its-mean.md#bounding-the-volume-by-the-first-and-last-blocks)

Write $a=s/n$. Combining the upper bound for $R/p$ with (5) gives

$$
 R_{x,n+s}\ge R\left(\frac{R}{p\omega_x}\right)^a
       \exp\{d[2a\log K-(C_0+C_2)a-C_3\log(2d)]\}.
$$

Since $\log K\ge(n/f)\log2$ and $d=O(f)$, the bracket exceeds $c s/f$ for $s\ge C f\log(2f)$ with a sufficiently large absolute $C$. Let $S$ be the total $R$ on the chosen heavy ratios. Convexity of $t^{1+a}$ with the weights $\omega_x$, supplying the missing weight at $t=0$, gives

$$
        T_{n+s}\ge e^{cs/f}p^{-a}
             \sum_x \omega_x(R_{x,n}/\omega_x)^{1+a}
                 \ge e^{cs/f}p^{-a}S^{1+a}.                            \tag{6}
$$

Here $S/T_n\ge 1-p^{-c_\epsilon}$, and $a$ is bounded. This proves (A).

For the longer range on a sequence with $\delta\to0$, the original inverse inequality gives $\delta n\gg n/f$ by its positive degree cost. Restrict now to ratios with $R_{x,n}\ge p^{1-2\delta}$. The discarded fraction is at most $e^{O(f)}p^{-\delta}\le e^{-c'\delta n}$. All retained ratios are heavy. Their upper bound for $R/p$ gives $nH\le\delta\log p$ since $2d\log K>C_0d$. Their forward counts satisfy $b_{x,n}\ge(1-o(1))p^{1-\delta}$ by smoothing. For $s\le n/(8\delta)$ we have $sH\le(\log p)/8$, so the volume proxy at $n+s$ exceeds $p^{4/5}$ for large $p$, by (4). For $1\le i\le n+s$ the norm of $\alpha^i-1$ has log magnitude at most $d\log2+(\delta+1/8)\log p<\log p$. Thus each retained ratio has order at least $n+s$, and (5) applies again with uniform constants. The bracket and Jensen arguments proving (6) are valid at this larger $a$. Since $a\le1/(8\delta)$ and $\delta\gg1/f$, raising $S/T_n$ to $1+a$ leaves an error $O(e^{-c''\delta n})$. [The original inverse inequality, equation (2)](when-the-reciprocal-progression-count-agrees-with-its-mean.md)

## Averaging over the measured length

The counts $T_m$ decrease with $m$ by truncation, in the length range used here. The first inequality of (5), summed on the heavy ratios, also gives $0\le h_+(m)\le\log 2+O(f\log(2f)/s+1/s)$ for $n\le m\le n+W$. With the specified $s$ this is uniformly bounded. Let $\mathbb E_m$ denote the average on progressions at $m$. Integrating the tails from (2), and using $0<H_x<\log 2$ and the preceding bound for the light contribution, gives

$$
 \mathbb E_m (H_x-h_-(m))_+ \ll f/s+p^{-c_\epsilon},\qquad
 \mathbb E_m (h_+(m)-H_x)_+\ll f\log(2f)/s+p^{-c_\epsilon}.
$$

Pointwise the absolute error $|H_x-h_+(m)|$ is at most

$$
   h_-(m)-h_+(m)+(H_x-h_-(m))_++2(h_+(m)-H_x)_+.
$$

Now $h_-(m)=h_+(m-s)$. In the sum of $h_-(m)-h_+(m)$ over consecutive integers $n+s\le m\le n+W-s$, all but at most $s$ boundary terms on each side cancel. Uniform boundedness and nonnegativity of $h_+$ give an upper bound $O(s)$ for this sum. Combining the estimates proves (1). It estimates the logarithmic measure at a high-count prime. A fixed positive lower bound along all such primes still requires an arithmetic or combinatorial input.
