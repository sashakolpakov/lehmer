# A uniform gap from bounded angular counting error

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit. Write $d=\deg P$ and $H=\log M(P)$. Assume that all the conjugates remain distinct on taking successive squares. This holds on the reduced list for the determinant problem. Write the arguments of the roots in turns and list them in cyclic order, lifting them so that $x_{i+d}=x_i+1$. Suppose that for some $A\ge0$ and offset $c$,

~~~math
                |d(x_i-c)-i|\le A\qquad (1\le i\le d).                  \tag{1}
~~~

Thus each argument can be matched to a vertex of one regular polygon within $A$ mean spacings. The moduli are arbitrary and arguments may coincide. For each fixed $A$ there is an explicit positive lower bound for $H$ at every degree. In particular, **matching within one mean spacing gives $H>1/100000$**. The degree-squared Gram determinant ratio consequently exceeds $1+1/50000$ on this family. Its series counting degrees that fail that margin is identically zero. [Gram-ratio inequality and reduction to units whose powers retain degree](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Put $h_0=\lceil4A+2\rceil$, $\nu=\lfloor2A+1/2\rfloor$ and

~~~math
             C_A=2h_0\log(2\pi h_0)+4\pi^2A^2/h_0.
~~~

For every integer $k\ge1$ we obtain

~~~math
 2(1-1/(kd))(2^k-1)H\ \ge
      \ \frac{k^2-1}{3}\log2-C_A-(1+\nu)\log k
                         -\frac{\nu(k-1)}2\log2 .                         \tag{2}
~~~

The quadratic term dominates for fixed $A$. One can use the first integer $k$ for which the right side exceeds one and take $H>2^{-k-1}$. Conversely along any reduced sequence with $H\to0$, even the best possible $A$ satisfies

~~~math
                   A\ge\tfrac13\log_2(1/H)-O(\log\log(1/H)).             \tag{3}
~~~

## Angular distances after truncation

Let $r_i=|\alpha_i|$, $D_{ij}=|\alpha_i-\alpha_j|/\sqrt{r_i r_j}$ and $T=\sum_{i<j}\log^+(1/(dD_{ij}))$. The normalized distance dominates the angular chord, since $D_{ij}^2=4\sin^2(\pi(x_j-x_i))+r_i/r_j+r_j/r_i-2$. We claim

~~~math
                   \log|\mathrm{disc}(P)|+2T\ge d\log d-dC_A.             \tag{4}
~~~

Indeed write $x_i=c+(i+e_i)/d$ with $|e_i|\le A$ and extend the errors periodically. Consider the ordered pairs $(i,i+m)$ at index difference $m$, with $1\le m<d$, and put $h=\min(m,d-m)$. Their angular differences are $m/d+(e_{i+m}-e_i)/d$. For $h>h_0$ the interval between this argument and $m/d$ stays at distance at least $h/(2d)$ from the integers. On this interval $f(v)=\log|2\sin(\pi v)|$ has second derivative at least $-\pi^2 d^2/h^2$, using $`|\sin(\pi v)|\ge2\,\mathrm{dist}(v,\mathbb Z)`$. Taylor's inequality bounds each log chord below by its regular-polygon value plus its linear correction minus $2\pi^2A^2/h^2$. The linear corrections sum to zero over $i$ at each $m$.

For $h\le h_0$ use $\log\max(D_{i,i+m},1/d)\ge-\log d$. The regular chord is at most $2\pi h_0/d$, so this costs at most $\log(2\pi h_0)$ per ordered pair. There are at most two offsets $m$ for every $h$, and $\sum_{h>h_0}h^{-2}\le1/h_0$. The sum of all truncated log distances is therefore within $dC_A$ from below of the regular-polygon log product $d\log d$. Since $\prod_i r_i=1$, the sum of untruncated normalized log distances over ordered pairs is the log discriminant. Truncation adds $2T$, proving (4).

Call a pair short when $D_{ij}<1/d$. Its angular distance in turns is less than $1/(4d)$ by the chord bound. Any arc of length $u<1$ contains at most $du+2A+1$ roots by (1), counting repeated angles with multiplicity. Indeed for the first and last lifted indices the difference of indices is at most $du+2A$. Each root consequently has at most $\nu$ short neighbors. Write $B$ for the total number of unordered short pairs. Then $2B/d\le\nu$.

## Divided differences in the original roots

Take the square Vandermonde matrix on the $N=kd$ nodes $\alpha_i^{2^j}$ with $0\le j<k$. They are all distinct. Within each level this is the degree hypothesis. Across levels the positive absolute logarithmic heights differ. At level $j$ the polynomial on the nodes is the minimal polynomial of $\alpha^{2^j}$. Its discriminant is at least $|\mathrm{disc}(P)|$ in absolute value, since the generated order is contained in the initial order in the same field. Between levels $j<l$ the resultant is divisible by $2^{d(j+1)}$. This follows from the congruence of the two power polynomials modulo $2^{j+1}$ and evaluation at the roots. The dyadic resultant calculation thus gives a lower bound on the squared determinant $V^2$ in absolute value,

~~~math
           \log |V|^2\ge k\log|\mathrm{disc}(P)|
                          +dk\frac{k^2-1}{3}\log2 .                         \tag{5}
~~~

[Proof of the dyadic resultant divisibility and sum over levels](../2026-12-11/dyadic-resultants-and-the-discriminant-of-the-original-unit.md#the-integral-factor-in-each-pairwise-resultant)

Within each level order the original roots by nondecreasing modulus, breaking ties in the same manner. For root $i$ let $E_i$ be its earlier short neighbors and $s_i=|E_i|$. Replace the row at $i$ by the divided difference on the original nodes $`\{\alpha_i\}\cup\{\alpha_j:j\in E_i\}`$. These replacements refer to the original rows. At each level they give a triangular linear transformation with diagonal entry $\prod_{j\in E_i}(\alpha_i-\alpha_j)^{-1}$. Write $V'$ for the determinant of the resulting matrix. Each short difference is divided out once per level. In (4) its term in $T$ combines with the logarithm of the divided-out distance by the equality

~~~math
    \log(1/(dD_{ij}))+\log|\alpha_i-\alpha_j|
                       =-\log d+\tfrac12(\log r_i+\log r_j).
~~~

Thus (4) and (5) imply

~~~math
 \log|V'|^2\ge kd\big(\log d-C_A+\tfrac{k^2-1}{3}\log2\big)
                +2kB\log d-k\sum_{\text{short }\{i,j\}}(\log r_i+\log r_j).
~~~

For the upper bound let $q=2^j$ at a given level. Before taking divided differences, column $l$ is the evaluation of $X^{ql}$ on the original roots, $0\le l<N$. Its order-$`s_i`$ divided difference is the complete homogeneous symmetric polynomial of degree $ql-s_i$ in the selected $s_i+1$ nodes, and is zero for $ql<s_i$. This follows by taking the same divided difference of the formal series $(1-Xz)^{-1}$, giving $z^{s_i}$ divided by the product of the $s_i+1$ factors $1-\alpha_jz$. Its coefficient has $\binom{ql}{s_i}$ monomials. All selected nodes have modulus at most $r_i$. The new row norm is therefore at most

~~~math
                 \sqrt N\,(qN)^{s_i}\max(1,r_i)^{q(N-1)-s_i}.
~~~

Each short pair is assigned to its later endpoint $i$, so $`2\sum_i s_i\log^+ r_i\ge\sum_{\text{short }\{i,j\}}(\log r_i+\log r_j)`$. Taking the squared Hadamard bound from these row norms and comparing with the lower bound cancels the potentially unbounded short-distance terms and all adverse endpoint-modulus terms. Since $\sum_i s_i=B$, $\sum_i\log^+r_i=H$ and $\sum_{j<k}2^j=2^k-1$, division by $kd$ gives (2) with $2B/d$ in place of $\nu$. The bound on the number of short neighbors gives the stated form.

## Constants and the small-measure limit

For $A=1$ take $k=19$, $h_0=6$ and $\nu=2$. The right side of (2) is

~~~math
               102\log2-3\log19-12\log(12\pi)-2\pi^2/3>10.7.
~~~

Use $\log2>69/100$, $\log19<3$, $\log(12\pi)<11/3$ and $2\pi^2/3<33/5$. The first bound follows by the first two terms in the odd power series for $\log((1+1/3)/(1-1/3))$. The next two follow by summing the exponential series through degree nine and using $\pi<22/7$. As $2(2^{19}-1)<10.7\cdot10^5$, this proves the asserted margin. Jensen's inequality for the Gram ratio yields $R(P)\ge e^{2H}>1+1/50000$.

For (3) take $k=\lfloor\log_2(1/H)\rfloor$ so that the left side of (2) is at most two. If $A>k$ the conclusion holds already. For $A\le k$, $C_A$ and $(1+\nu)\log k$ are both $O(k\log k)$ with absolute constants. Rearranging (2) gives $\nu\ge2k/3-O(\log k)$. Since $\nu\le2A+1/2$, this yields (3). The missing unrestricted estimate would have to handle angular counting errors growing with degree.

## A test using only the first angular moments

For $u_i=\alpha_i/r_i$ put $S_m=\sum_i u_i^m$ and $a=d^{-1}\sum_{m=1}^{2d}|S_m|^2/m$. In every degree, $a\le9/5$ implies $H>1/2000$ and hence $R(P)>1001/1000$. No restriction on the moduli, the smallest pair distance or the matching error in (1) is needed. For comparison the regular polygon gives $a=3/2$.

The divided-difference proof of (2) only used (1) to bound two quantities. The first is the deficit $\log d-d^{-1}(\log|\mathrm{disc}(P)|+2T)$, bounded above by $C_A$ in (4). The second is $2B/d$, bounded above by $\nu$. Angular smoothing gives the upper bound $5/2+10a$ for the first quantity. [Smoothed angular product and finite Fourier truncation](a-degree-tail-test-from-angular-moments-and-close-conjugates.md#truncating-the-fourier-sum-at-frequency-2d)

For the second quantity take the nonnegative Fejér kernel $K_d(\theta)=d^{-1}|\sum_{j=0}^{d-1}e^{ij\theta}|^2$. If a pair is short and its angular distance in radians is $\theta$, then $d\theta/2\le d\arcsin(1/(2d))\le\pi/6$ by convexity of the arcsine on $[0,1/2]$. Since $\sin t/t\ge3/\pi$ on $[0,\pi/6]$, this gives $K_d(\theta)\ge9d/\pi^2$, including at zero. The $d$ diagonal terms sum to $d^2$. Expanding the Fourier polynomial, then subtracting this same $d^2$ from both sides, gives

~~~math
    (9d/\pi^2)\,2B\le 2\sum_{m=1}^{d-1}(1-m/d)|S_m|^2
                        \le (d/2)\sum_{m=1}^{d-1}|S_m|^2/m.
~~~

Thus $2B/d\le\pi^2a/18$. In (2) use $C_A=5/2+10a$ and $\nu=\pi^2a/18$ as the two available bounds. If $a\le9/5$, these are at most $41/2$ and one, respectively, since $\pi^2<10$. At $k=13$, using $69/100<\log2<7/10$ and $\log13<13/5$, the right side exceeds

~~~math
             56(69/100)-41/2-2(13/5)-6(7/10)=437/50.
~~~

Since $2(2^{13}-1)/2000<437/50$, the stated strict height bound follows. A separate estimate treats the rate at which angular energy must grow along hypothetical small-measure sequences. [Angular energy at small measure](the-angular-energy-needed-for-a-small-measure.md)
