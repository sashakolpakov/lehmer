# A finite Abel test at the last whole block

Take a prime $p>2$, $`n=\lceil\log_2p\rceil`$ and an element $x$ of order at least $n$ modulo $p$. Let

~~~math
   Y_m=\left\{\sum_{i=0}^{m-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\},
   \qquad S_m=\ln|Y_m|,\qquad P=\ln p .
~~~

Put $`S=S_n`$, $s=S/n$, $y=S/P$, and $J=\lfloor1/y\rfloor$. Equivalently $J$ is the last integer for which $`|Y_n|^J\le p`$. The following question involves **just two ordinary sumsets**.

> Does there exist an absolute $\epsilon>0$ such that at all sufficiently large eligible inputs
>
> ```math
>                     |Y_{Jn}|\le p^{1-\epsilon}|Y_n| \ ?
> ```

The statement is equivalent to uniform exponential growth at width $n$. We show why the boundary case of this test would force a precise matching law on the first block, even without minimizing over the multiplier.

## The finite average

Write $q=e^{-y}$ and put

~~~math
 D=1-\frac{S_{Jn}-S}{P},\qquad
 U_j=1-\frac{S_{(j+1)n}-S}{P},\qquad
 \mathcal B=(1-q)\sum_{j=0}^{J-2}q^j U_j+q^{J-1}U_{J-1}.
~~~

For $J=1$ the sum is empty. At every input,

~~~math
 \boxed{\displaystyle
       \frac{D}{e}\le e^{D-1}-e^{-1}
               \le\mathcal B-e^{-1}\le 2D .}                          \tag{1}
~~~

Consequently the question is equivalent to separating $\mathcal B$ uniformly from $1/e$. There is no unknown convergence rate for an infinite tail in (1). The integer $J$ is $O((\ln n/\ln\ln n)^3)$ by the [all-prime estimate (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant).

To prove (1), cap the index in $`U_j`$ at $J-1$ and call the result $`V_j`$. Each extra block contributes between zero and $S$ by addition of a dilate of $`Y_n`$. Thus $y\le D\le1$ and for all $j\ge0$,

~~~math
             \max(D,1-jy)\le V_j\le D+(1-jy)_+ .
~~~

The upper bound follows by counting backwards from block $J$. We have $`\mathcal B=\int_0^\infty e^{-t} V_{\lfloor t/y\rfloor}\,dt`$. Integrating $\max(D,1-t)$ yields $e^{D-1}$, and integrating $`D+y+(1-t)_+`$ gives $D+y+e^{-1}$. This proves (1).

## The Tauberian conclusion on the original word

Suppose that $\mathcal B\to e^{-1}$, equivalently $D\to0$. Then $s\to0$ and $`S_{Jn}\sim P\sim JS`$. Choose a uniform $k$-subset $A$ of $1,\ldots,n-1$ and let $`\mu_A`$ denote the distribution of a uniform subset sum on these positions. With $z=k/(n-1)$ assume $\ln(1/z)=o(\ln(1/s))$. Then

~~~math
        \boxed{\displaystyle
       \mathbb E_A\frac12\sum_{u\bmod p}|\mu_A(u)-\mu_A(u-1)|
                         \sim\frac2{\sqrt\pi}\sqrt{s/z}.}            \tag{2}
~~~

In particular at half the positions the square of the mean unmatched fraction is asymptotic to $8s/\pi$. No hypothesis on the ratio of $s$ to a minimum over degrees is used in this direction.

### A slope forced by the last block

Take the primitive gcd $G$ of the initial minimizing relations at threshold $\ln\sqrt2$ in the [full-width lift, estimate (2)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#the-available-determinant-at-the-full-length). For its hypotheses take the auxiliary block number $\lfloor(\ln2)/(2s)\rfloor$. Then $G$ is monic with unit constant coefficient and $G(x)=0\bmod p$. For $d=\deg G$, $H=\ln M(G)$ and $X=S-nH$ we have

~~~math
          d\ln(1/s)\ll X,\qquad
          F_G(n+d)-nH\ll X,\qquad 0\le X\le S,                       \tag{3}
~~~

where $`F_G(m)`$ is the log covolume of the fitting multiples in width $m$. In particular $d=o(S)$. The excess $`F_G(m)-(m-d)H`$ is nonnegative, nondecreasing and concave, so $`F_G(2n)-F_G(2n-1)-H\ll X/n`$. The [bound from one increment (2)](a-logarithmic-bound-for-the-excess-at-every-divisor.md#a-bound-from-one-increment) now gives

~~~math
      F_G(Jn)\le JnH+O(X(1+\ln J)).
~~~

By [counting the projected cube (8)](the-support-cost-in-the-half-mask-bound.md#a-polynomial-at-a-fixed-threshold),

~~~math
      S_{Jn}\le JnH+O(X(1+\ln J)+d\ln(eJn/d))=JnH+o(n).
~~~

Indeed $J\asymp1/s$, $X\le ns$ and $d\ll ns$. Since $`S_{Jn}\sim JS`$, we obtain $H\sim s$ and $X=o(S)$. Returning to (3) gives $`F_G(n)\le S+o(S)`$.

### Equality of the two information bounds

First retain sites independently with probability $z$, still with $\ln(1/z)=o(\ln(1/s))$. Denote the mean masked entropies in nats on $l$ sites by $`f_l^*`$ for reading modulo $G$ over the integers, and $`f_l^p`$ for reading at $x$ modulo $p$. Write $`I_l^*,I_l^p`$ for the respective mean informations on a fresh fair bit forced at position zero when positions $1,\ldots,l-1$ are sampled. Each increment $`f_l-f_{l-1}`$ equals $`z I_l`$ by conditioning on the inclusion of zero, since the shift is invertible in both readings. The informations decrease with $l$ by adding noise, and $`I_l^*\ge I_l^p`$.

We have $`f_n^*\le S+o(S)`$ by the [projected covariance entropy estimate (6)](entropy-and-support-on-longer-words-from-one-endpoint.md#repetition-and-the-dimension-of-the-projection) with the fitting multiples of $G$, using $`F_G(n)+O(d)\le S+o(S)`$. At the other end,

~~~math
                            f_{Jn}^p=P-o(n).                        \tag{4}
~~~

Indeed take the [relation lattice cost](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field) at threshold $v=\sqrt s$ and write $`C_v(l)`$ for its value on $l$ sites. At width $n$ the fitting multiples of $G$ are a trial giving $`C_v(n)\le F_G(n)+vd\le S+o(S)`$. Thus the codimension there is at most $`C_v(n)/v=O(n\sqrt s)`$ by integrality of squared covolumes. In particular the minimizer is nonzero. By nesting under padding and shifting, each additional site increases the rank by at least one. Hence the codimension $b$ at width $Jn$ is also $O(n\sqrt s)$, giving $b\ln(eJn/b)\ll n\sqrt s\ln(1/s)=o(n)$. Put $`C_v=C_v(Jn)`$. The [general projection count](entropy-and-support-on-longer-words-from-one-endpoint.md#counting-the-longer-words) gives $`S_{Jn}\le C_v+O(b\ln(eJn/b))=C_v+o(n)`$, with zero error term at $b=0$. Thus $`C_v\sim P`$. Apply the [random subset estimate (5)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) with retention $z$ and threshold $v$. Its relative error tends to zero, and its negative log Fourier integral bounds Shannon entropy from below. This proves (4).

It follows that

~~~math
       (1+o(1))s/z\ \le\ \frac{f_{Jn}^p-f_n^p}{(J-1)nz}
                      \ \le\ I_n^p\ \le\ I_n^*
                      \ \le\ \frac{f_n^*}{nz}
                      \ \le\ (1+o(1))s/z.                           \tag{5}
~~~

The first bound uses $`f_n^p\le S=o(P)`$ and $Jn s\sim P$.

### A linear observation with multiplicities

Write the fair bits as $`(1+X_i)/2`$ with independent fair signs $`X_i`$, and write $`B_i`$ for the independent retention indicators for $`1\le i<n`$. Use the strict interior roots of $G$, retaining each multiplicity. In the real power basis modulo their monic product let $T$ be multiplication by the variable and $u$ the vector for one. This space is nonzero since $H>0$ and $G$ has unit constant. Put

~~~math
    u_j=T^j u,\qquad R=\sum_{j\ge0}u_j u_j^{\mathsf T},\qquad
    \rho=u^{\mathsf T}R^{-1}u,\qquad c_j=u^{\mathsf T}R^{-1}u_j/\rho.
~~~

The series converges by the spectral radius and $R$ is positive definite by the initial power basis. We have $R-uu^{\mathsf T}=TRT^{\mathsf T}$, so $`1-\rho=|\det T|^2=e^{-2H}`$, and $R^{-1/2}TR^{1/2}$ is a contraction. Consequently $`c_0=1`$, $`|c_j|\le1`$ and $`\sum c_j^2=1/\rho`$.

The real variable $`W=X_0+\sum_{j=1}^{n-1}B_jc_jX_j`$ is determined by the mask and the reading modulo $G$, using the centered word. Let $`M_*,M_p`$ be the conditional means of $`X_0`$ given the mask and each respective reading. With $\lambda=\sqrt{2s/z}$, (5) and [conditional Pinsker](a-lower-bound-for-every-small-endpoint-deficit.md#entropy-lost-in-reduction) give

~~~math
   \mathbb E M_*^2\le 2I_n^*\sim\lambda^2,\qquad
   \mathbb E(M_*-M_p)^2\le 2(I_n^*-I_n^p)=o(\lambda^2).
~~~

Now $`\mathbb E M_*W=1`$ while $\mathbb E W^2\le1+z/\rho\sim1/\lambda^2$. Thus $\lambda^2\mathbb E W^2\to1$ by Cauchy–Schwarz and $`\mathbb E(M_p/\lambda-\lambda W)^2\to0`$ by expansion. The independent centered summands of $\lambda W$ are bounded by $\lambda\to0$, so the triangular array central limit theorem and the bounded second moments give $`\mathbb E|M_p|/\lambda\to\sqrt{2/\pi}`$. The mean absolute posterior sign equals the mean total variation at step one. This proves (2) for independent sampling.

For fixed size, sandwich the distance between its binomial averages with retention $(1\pm\epsilon)z$ for any fixed $`0<\epsilon<1/2`$, capping the larger at one. The distance is nonincreasing with the size. Binomial concentration therefore costs at most $`\exp(-c_\epsilon k)`$, with no cost at the capped endpoint. This is negligible by the lower bound on $s$ used after (1) and the condition on $z$. Let $\epsilon\downarrow0$ to obtain (2).

## Why the strict inequality suffices

If uniform exponential growth holds, $D\ge y$ has a uniform positive lower bound. Conversely, if growth fails, the [degree comparison at the end of the width argument](the-growth-after-matching-on-half-the-positions.md#what-is-still-needed) produces inputs with $s\to0$ and $`s\sim h_n`$, where $`h_n`$ is the minimum positive log Mahler measure through degree $n$. On this sequence $a=\pi\delta^2/8\sim s$, where $\delta$ is the half-sample distance, and $`\max(h_n,2P/r)\sim s`$ for $`r=\mathop{\mathrm{ord}}_p(x)`$. Apply [the sharp formula (2)](the-growth-after-matching-on-half-the-positions.md#a-finite-count-at-two-widths) at $m=Jn$, one reading and binary digits. It gives $`S_{Jn}=P-o(n)`$ since $JS=P+O(S)$. Thus $D\to0$, proving the equivalence.

The two-count test remains open. The forward implication (2) is an additional restriction on **any** sequence approaching its boundary. It recovers the one-step matching asymptotic at the first block from the final count alone once the size of that block's sumset is given.
