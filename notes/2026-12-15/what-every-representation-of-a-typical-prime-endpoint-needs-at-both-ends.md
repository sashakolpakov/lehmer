# What every representation of a typical prime endpoint needs at both ends

For each large integer $n$, put $k=\lfloor\log_2 n\rfloor$. Among primes $2^{n-1}<p<2^n$ and multipliers of order greater than $p^{1/3}$, choose a pair minimizing the number of distinct binary subset sums of its first $k$ powers. Break ties by the least prime and then the least positive multiplier. At this one pair write $S_j$ for the set of sums on $1,x,\ldots,x^{j-1}$ and $Y_j=|S_j|$. Let $`s_*`$ be the infimum of the limiting log support per position over nontorsion algebraic units.

For every sequence of windows with $j\ge0$, $j+h\le n$ and $h/(k\ln k)\to\infty$,

~~~math
                  \frac1h\ln\frac{Y_{j+h}}{Y_j}\longrightarrow s_* .       \tag{1}
~~~

At the single width $n$ there is an unconditional count. Set $h=\lceil k(\ln k)^5\rceil$ and fix $0<c<3/4$. A proportion tending to one of the **distinct endpoints** in $S_n$ have the following property. Every binary word representing the endpoint has at least

~~~math
                 c h\,\frac{(\ln\ln k)^2}{(\ln k)^3}                       \tag{2}
~~~

ones and at least that many zeros in each of its first and last $h$ positions. The earlier result treats the mean boundary in the last half of the widths. Here the error depends only on the window length and the native degree, uniformly in the starting position. Positivity of $`s_*`$ remains open. [Prime selection and equality of the native and modular word partitions](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md)

## A bound uniform in the prefix length

Let $\alpha$ be a reciprocal nontorsion algebraic unit of degree $d$. Write $H=\ln M(\alpha)$, $s$ for the number of exterior conjugates and $u=d-2s$ for the number on the unit circle. Let $A_j$ be the native binary support and $b=\inf_{j\ge1}j^{-1}\ln|A_j|$. For $h\ge1$ and $j\ge0$ one has

~~~math
 hb-E(d,h)\le \ln\frac{|A_{j+h}|}{|A_j|}\le\ln|A_h|,
 \qquad E(d,h)=u\ln(d+h)+(d+2s)\ln d+3dH+d\ln12 .                      \tag{3}
~~~

To count decompositions of $z=a+\alpha^j v$, with $a\in A_j$ and $v\in A_h$, fix one possible value $v_0$. At a contracting conjugate of modulus $r$, the two upper words give $|v-v_0|\le1/(1-r)$. At an expanding conjugate of modulus $r$, the two lower words divided by $\alpha^j$ give $|v-v_0|\le1/(r-1)$. At a neutral conjugate the upper words give $|v-v_0|\le h$. All differences here denote values in the indicated embedding.

In the Minkowski embedding of $\mathbb Z[\alpha]$, add a half-open power-basis fundamental cell to every possible $v-v_0$. Its covolume is $\sqrt D$, where $D$ is the absolute polynomial discriminant. Adding the cell gives radii bounded by $2/(1-r)$, $2r^d/(r-1)$ and $h+d$ in the three cases. In the normalized real coordinates, a conjugate pair uses the real and imaginary parts scaled by $\sqrt2$. Hence the enclosing box has volume at most $(2\sqrt2)^d$ times the product of the radii over all conjugates. The cells have disjoint interiors. [Power-basis covolume and the equal-width decomposition bound](../2026-12-14/how-much-ordinary-subset-sum-growth-survives-block-concatenation.md)

Pair every exterior root $\rho$ of modulus $r$ with $1/\bar\rho$, and put $g_r=r-r^{-1}$. In the Vandermonde matrix subtract the corresponding interior row from the exterior row and divide by the difference of the roots. The new row has Euclidean norm at most $d^{3/2}r^{d-2}$ by the difference-of-powers identity. Each remaining row has norm at most $\sqrt d$. Hadamard's bound gives

~~~math
       \prod_{|\rho|>1}g_{|\rho|}^{-2}
              \le d^{d+2s}e^{2(d-2)H}/D .
~~~

The product of the two box radii at a reciprocal pair is at most $16r^{d+1}/g_r^2$, since $(r+1)^2/r\le4r$. As $16^s\le4^d$ and $D\ge1$, division of the box volume by $\sqrt D$ bounds the number of possible $v$ by $e^{E(d,h)}$. Each $v$ determines $a$. Consequently $|A_{j+h}|\ge |A_j||A_h|e^{-E(d,h)}$. Submultiplicativity gives the other inequality in (3).

At the selected prime the earlier transfer theorem identifies every word partition through width $n$ with that at one nontorsion unit of degree $d\le k$. This unit is eventually reciprocal. In fact $k^{-1}\ln Y_k<\ln(6/5)$ eventually, while its native rate $b$ is at least $I(H)\ge(1-e^{-2H})/2$. The latter inequality follows from the second derivative $1/(1-t^2)\ge1$ of the binary relative entropy at $t=\sqrt{1-e^{-2H}}$. These bounds give $M(\alpha)<1.3$, below Smyth's lower bound for a nonreciprocal unit. Also $I(H)=H+O(H^2)$ at zero. [Native atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Smyth's nonreciprocal bound](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

Under the window hypothesis in (1), $E(d,h)=o(h)$ uniformly since $d\le k$ and $k\ln(k+h)/h\to0$. The lower bound in (3) applies with $`b\ge s_*`$. Splitting the upper word into length-$`k`$ blocks gives $h^{-1}\ln Y_h\le k^{-1}\ln Y_k+k\ln2/h$. The selection theorem gives $`k^{-1}\ln Y_k\to s_*`$, proving (1).

## Counting suffixes and prefixes at one width

A prescribed suffix of length $h$ occurs at exactly $Y_j$ of the endpoints in $S_{j+h}$, by translation. A prescribed prefix occurs at the same number by translation and invertible dilation. In particular, if $C_{j,h}(\delta)$ is the least number of suffix words whose completions cover a fraction $\delta$ of those endpoints, then for $0<\delta\le1$,

~~~math
              \delta Y_{j+h}/Y_j\le C_{j,h}(\delta)\le Y_h .
~~~

For the upper bound take one word per upper-block value. Thus $`h^{-1}\ln C_{j,h}(\delta)\to s_*`$ for each fixed $\delta$ throughout the windows of (1).

Write $\ell(k)=(\ln\ln k/\ln k)^3$. Louboutin's bound gives $I(H)\ge(9/4-o(1))\ell(k)$ for the selected factors. Indeed $d\le k$, the scale is eventually decreasing and bounded degrees have a fixed positive minimum at bounded measure. Monotonicity of $I$ and its expansion at zero preserve the leading constant. At the stated $h=\lceil k(\ln k)^5\rceil$, (3) has $E(d,h)=O(k\ln k)=o(h\ell(k))$. [Louboutin's constant in Smyth's survey](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

Put $q=c(\ln\ln k)^2/(\ln k)^3$. The number of length-$`h`$ suffixes with at most $qh$ ones is bounded by $\exp(h[-q\ln q-(1-q)\ln(1-q)])=\exp((3c+o(1))h\ell(k))$. Multiplying by $Y_{n-h}$ and dividing by $Y_n$ bounds the proportion of endpoints admitting **any** such suffix by $\exp[-(9/4-3c-o(1))h\ell(k)]$. Complement the bits to count sparse zeros, and apply the prefix count at the other end. The sum of the four exceptional proportions tends to zero, proving (2).

## A bound at each individual step

For $0\le j<n$ let $e_j$ be the fraction of $y\in S_j$ for which $y+x^{-1}\notin S_j$. Write $\lambda_1\ge\cdots\ge\lambda_s>0$ for the negative logarithms of the contracting root moduli of the selected native unit. Then

~~~math
 e_j\ge\frac{W}{1+W},\qquad
 W=\max_{1\le t\le s}\frac{\lambda_1+\cdots+\lambda_t}{\sqrt t}
     \ \ge\ \frac H{\sqrt s}.                                              \tag{4}
~~~

The identity $e_j=Y_{j+1}/Y_j-1$ follows by taking the union $xS_j\cup(xS_j+1)$. Thus the exact partition transfer identifies $e_j$ with its native value. Consider a native run of $m+1$ occupied points in the direction $\alpha^{-1}$ with $m\ge1$. Subtract words at its two ends and multiply by $\alpha$. A polynomial $m+\sum_{i=1}^j c_iT^i$, with $|c_i|\le1$, vanishes at $\alpha$. Jensen's formula on the circle of radius $R<1$ and the quadratic mean bound therefore give

~~~math
 m^2\left(\exp\!\left[2\sum_{|\rho|\lt R}\ln(R/|\rho|)\right]-1\right)
            \le \sum_{i=1}^j |c_i|^2R^{2i}\le\frac{R^2}{1-R^2}.
~~~

Take $S=\sum_{i\le t}\lambda_i$ and $R=e^{-S/(2t)}$. The root sum is at least $S+t\ln R=S/2$, by keeping the positive contributions from the chosen $t$ roots. Hence $m^{-2}\ge(e^S-1)(e^{S/t}-1)\ge S^2/t$. Each maximal run contributes one boundary point and has at most $1+1/W$ sites, proving (4). It gives an unconditional bound of order $\ell(k)/\sqrt k$ at every single step. The stronger rate in (1) is an average over the specified window.
