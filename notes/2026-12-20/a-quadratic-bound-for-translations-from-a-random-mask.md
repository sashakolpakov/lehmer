# A quadratic bound for translations from a random mask

A translation chosen from a random set of contracting directions yields a quadratic exponential bound with a weight on all the sites to the right of a cut. This removes the logarithm in the bound on the ratio of two window return probabilities **at every width at an algebraic unit**, independently of its degree. The argument controls small window means as well as large ones.

## The bound on consecutive returns

Take a nontorsion algebraic unit $\beta$ of log Mahler measure $H$ and set $h=\min(H,1)$. Take a Haar character $\chi$ of the additive group $\mathbb Z[\beta]$, and $z_i=\chi(\beta^i)$. For integers $1\le b\le m$ take the windows $\mathcal B_y=y+[0,b)$ modulo $m$ for $0\le y<m$. For any set $A$ of positions in $[0,m)$ write

~~~math
       W_A(\chi)=\frac1m\sum_{y=0}^{m-1}
                      \left|\frac1b\sum_{i\in\mathcal B_y\cap A}z_i\right|^2,
          \qquad W=W_{[0,m)},\qquad D_k=\mathbb E W^k .
~~~

We truncate each window to the positions of $A$ and keep the same denominator $b$. The sampling interpretation of $D_k$ is the [probability of return with one pair per window](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds), for $k$ windows using ordinary equality of the sums at $\beta$.

**Theorem.** With absolute constants and $j=\lceil m/b\rceil$,

~~~math
   \boxed{\displaystyle D_{2j}\le\left(\frac{Cj}{hm}\right)^j D_j,
       \qquad \frac{D_j}{D_{j-1}}\le\frac{C'}{bh}.}                    \tag{1}
~~~

In particular conditional on return the probability that the two positions chosen in the first window coincide is at least $ch$. Indeed the probability is $D_{j-1}/(b D_j)$ by deletion. Also the expected fraction covered by the returning windows is $\gg h$ by [the cancellation bound in (5)](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds). These conclusions transfer unchanged to a reduction at any prime where all the relevant returns lift. The estimate still allows $h$ arbitrarily small.

## A relative bound at any cut

Call $R$ a set of positions in $[c,m)$ for an integer cut $0\le c\le m$. For every integer $k\ge2$ and all complex numbers $s_i$,

~~~math
 \boxed{\displaystyle
   \mathbb E W_R^k \exp\left(\Re\sum_{i\lt c} s_i z_i\right)
       \le \exp\left(C k+\frac C h\sum_{i\lt c}|s_i|^2\right)
                                                       \mathbb E W_R^k .} \tag{2}
~~~

Here the indices begin at zero. Replacing $s_i$ by $|s_i|$ gives an upper bound on the left, by the nonnegative Fourier coefficients of $W_R$ and character orthogonality after expanding the exponentials. Thus take real nonnegative $s_i$. Put $p=h/2$. It suffices to handle $s_i=p t_i$ with $0\le t_i\le1/2$, since any $s_i>p/2$ can be removed at log cost at most $s_i\le 4s_i^2/h$.

### Random translates

Use the [contracting directions and evaluation identities (5)](translating-a-character-on-one-side-of-an-interval.md#the-gaussian-on-the-contracting-directions). There is a real additive functional on $\mathbb Z[\beta]$ with values $d_i$ at the powers $\beta^i$, for $i\in\mathbb Z$, such that

~~~math
                   d_0=1,\qquad
              \sum_{i>0} d_i^2=\frac1{e^{2H}-1}\le\frac1{2h}.         \tag{3}
~~~

Use independent indicators $B_i$ with probability $p$ for $0\le i<c$, writing $`\mathcal I=\{i:B_i=1\}`$. Independently take real independent variables $U_i$ with a common law whose characteristic function $\phi(t)=\mathbb E e^{\mathrm i t U_i}$ is real, nonnegative and supported in $[-1/4,1/4]$, with $1-\phi(t)\le C t^2$. For instance use the square modulus of the Fourier transform of a smooth nonnegative nonzero function supported in $[-1/8,1/8]$ as the density after normalization, taking angular frequencies. Its characteristic function is the normalized autocorrelation, and its second moment is finite.

Write $\chi+v$ for the translated character with phases $z_l e^{\mathrm i v_l}$ where

~~~math
                         v_l=\sum_{i\in\mathcal I} U_i d_{l-i}.
~~~

This is a character because multiplication by $\beta^{-i}$ gives each shifted functional. Every pair of suffix positions $l,r\ge c$ satisfies

~~~math
          \mathbb E_{B,U} e^{\mathrm i(v_l-v_r)}
             =\prod_{i\lt c}\big(1-p+p\phi(d_{l-i}-d_{r-i})\big)
                    \ge c_0>0                                        \tag{4}
~~~

for an absolute constant $c_0$. Indeed $1-p\ge1/2$ and the negative logarithm of the product is at most $C p\sum_{i<c}(d_{l-i}-d_{r-i})^2=O(1)$ by (3).

### A test on the selected positions

Fix the mask. Define its cost

~~~math
       S_{\mathcal I}=\sum_{i\in\mathcal I}t_i^2+
         \sum_{\substack{i,l\in\mathcal I\\i\lt l}} t_i t_l d_{l-i}^2 .
~~~

For arbitrary real phases $\theta_i$ we claim

~~~math
   \mathbb E_U\exp\left(\sum_{i\in\mathcal I}t_i\cos(\theta_i-v_i)\right)
                            \le e^{C S_{\mathcal I}}.                 \tag{5}
~~~

The joint characteristic function of the $v_i$ is nonnegative, by the product of copies of $\phi$. Thus expansion in characters removes $\theta_i$ for an upper bound. By $e^x\le(1+x)e^{C x^2}$ for $|x|\le1/2$ it remains to bound the mean product of $1+t_i\cos v_i$.

Insert the factors in order of decreasing index. When inserting $i$ set

~~~math
             F=\prod_{l\in\mathcal I,\ l>i}(1+t_l\cos v_l),\qquad
             \mathcal D=\sum_{l\in\mathcal I,\ l>i}d_{l-i}\partial_{v_l}.
~~~

Regard $F$ as a function of formal angles before evaluating at the random translates. Every Fourier term of $\cos v_i F$ has a factor $e^{\pm\mathrm i v_i}$ and later frequencies $k_l$. Its expectation vanishes unless

~~~math
          \left|\pm1+\sum_{l\in\mathcal I,\ l>i} k_l d_{l-i}\right|
                            \le 1/4 .
~~~

This follows by integrating in $U_i$ and using $d_0=1$. Hence applying $-\mathcal D^2$ to the later factor multiplies each surviving term by at least $9/16$. All the term expectations are nonnegative. We get

~~~math
    \frac9{16}\mathbb E_U(\cos v_i F)
      \le \mathbb E_U(\cos v_i(-\mathcal D^2 F))
      \le \mathbb E_U|\mathcal D^2 F|.
~~~

The expectation of $\mathcal D^2 F$ is nonpositive by the same Fourier positivity. Also $\mathcal D^2 F\ge F\mathcal D^2\ln F\ge-C F\sum_{l\in\mathcal I,\ l>i} t_l d_{l-i}^2$ by differentiating the logarithm and using $t_l\le1/2$. Therefore the mean absolute value is bounded by twice this bound for the mean negative part. Inserting the factor at $i$ now increases the log integral by at most $C t_i\sum_{l\in\mathcal I,\ l>i} t_l d_{l-i}^2$. Summing proves (5).

### Integrating with one translated factor

Write $Y=W_R(\chi)$, $Y'=W_R(\chi+v)$ and

~~~math
            F_0=\exp\left(p\sum_{i\lt c}t_i\Re z_i\right),\qquad
            Z=\mathbb E Y^k F_0,\qquad
            T=\mathbb E Y'Y^{k-1}F_0 .
~~~

Expectations now include all the random choices. We may assume $R$ is nonempty. By (4) and Fourier positivity,

~~~math
                 c_0 Z\le T\le Z .
~~~

Indeed expanding $Y'$ as a sum over pairs of positions, each term in $Z$ after Haar integration is nonnegative and is multiplied in $T$ by a number in $[c_0,1]$. For fixed $v$, Haar integration of either $Y'Y^{k-1}F_0$ or $(Y')^2Y^{k-2}F_0$ is at most $Z$, since the extra phases may be removed for an upper bound.

Use the joint probability $Q$ with density $Y'Y^{k-1}F_0/T$. Its relative entropy against the probability of density $Y^k F_0/Z$ gives

~~~math
           \mathbb E_Q\ln(Y'/Y)\ge\ln(T/Z)\ge\ln c_0.                 \tag{6}
~~~

Equivalently apply Jensen to $Y/Y'$ under $Q$, with mean at most $Z/T$. The ratios are well-defined $Q$-almost surely since $k\ge2$. For the mask penalty we have

~~~math
      \mathbb E_Q S_{\mathcal I}
        \le c_0^{-1}\mathbb E_B S_{\mathcal I}
        \le C p\sum_{i\lt c} t_i^2 .                                     \tag{7}
~~~

The first inequality follows from the fixed-$`v`$ bound, and the second from independence, $2t_i t_l\le t_i^2+t_l^2$ and (3).

Put $A=\sum_{i<c}(B_i-p)t_i\Re z_i$. Cauchy–Schwarz gives

~~~math
    \mathbb E_Q |A|
     \le\frac{(\mathbb E (Y')^2Y^{k-2}F_0)^{1/2}
               (\mathbb E Y^k F_0 A^2)^{1/2}}{T}
     \le c_0^{-1}\left(p\sum_{i\lt c}t_i^2\right)^{1/2}.                  \tag{8}
~~~

The second factor uses only the variance of a sum of independent indicators, with $\chi$ fixed.

On the other hand

~~~math
                    \mathbb E (Y')^k F_0 e^{A-C S_{\mathcal I}}
                                            \le \mathbb E Y^k .        \tag{9}
~~~

Indeed change variables from $\chi$ to $\psi=\chi+v$ by Haar invariance. Given $\psi$ and the mask, $F_0 e^A$ is exactly the exponential in (5), with $\theta_i$ the angle of $\psi(\beta^i)$. Apply (5). The left side of (9) can also be written as

~~~math
             T\,\mathbb E_Q\exp\left((k-1)\ln(Y'/Y)+A-C S_{\mathcal I}\right).
~~~

The omitted set $Y=0$ is Haar null, since $Y$ is a nonzero trigonometric polynomial on a torus. This also follows by induction in the number of variables using finiteness of the zero set in one variable. For the lower bound it would suffice to restrict to $Y>0$. By Jensen and (6)–(8) the last display is at least

~~~math
                        Z\exp\left(-C k-Cp\sum_{i\lt c} t_i^2\right).
~~~

This proves (2).

## Quadratic moments on opposite sides

Take $L\subseteq[0,c)$, $R\subseteq[c,m)$ and put $a_L=\min(1,|L|/b)$. For nonempty $L$, $k\ge\max(2,m/b)$ and a sufficiently small absolute $c_1>0$, we have

~~~math
        \mathbb E W_R^k \exp(c_1 hm W_L/a_L)
                                 \le e^{Ck}\mathbb E W_R^k .         \tag{10}
~~~

Indeed set $T_L(y,i)=\mathbf1_{i\in\mathcal B_y\cap L}/b$ as a matrix on the cycle, so $`mW_L=\|T_L z\|^2`$. The operator norm squared of $T_L$ is at most one by Jensen, and the trace of $`T_L^*T_L`$ is $|L|/b$. Hence the operator norm squared is at most $a_L$.

For a vector $g$ of independent standard complex Gaussians, each of density $\pi^{-1}e^{-|w|^2}$, one has $`\mathbb E_g\exp(2\Re\langle g,u\rangle)=e^{\|u\|^2}`$. Use $`u=\sqrt{c_1 h/a_L}\,T_L z`$. Apply (2) with the resulting linear coefficients at fixed $g$. The additional factor after averaging over $g$ is at most

~~~math
       \mathbb E_g e^{4C c_1\|T_L^*g\|^2/a_L}
           =\prod_l (1-4C c_1\lambda_l/a_L)^{-1}
           \le \exp\left(8C c_1 |L|/(b a_L)\right),
~~~

where $\lambda_l$ are the eigenvalues of $`T_L^* T_L`$. We used $4C c_1\le1/2$. The exponent is $O(k)$, proving (10).

Expanding the exponential in (10) and using $k!\le k^k$ gives, now including empty sets,

~~~math
            \boxed{\displaystyle
        \mathbb E W_L^k W_R^k
               \le \left(\frac{C k a_L}{hm}\right)^k D_k .}          \tag{11}
~~~

Indeed $\mathbb E W_R^k\le D_k$ by comparing the nonnegative Fourier coefficients before taking the powers.

## Splitting the window energy at a cut

Initially let $j$ be any integer at least $\max(2,\lceil m/b\rceil)$. Identify $\sqrt{W_A}$ with the Euclidean norm of the vector $m^{-1/2}T_A z$. For disjoint sets these vectors add. Partition $[0,m)$ into $\lceil m/b\rceil$ consecutive blocks of length at most $b$. If a block boundary gives a prefix $L$ and suffix $R$ with both norms at least $\sqrt W/4$, use (11) with $k=j$ to bound the integral of $W^{2j}$ on this event by

~~~math
                   \left(\frac{Cj}{hm}\right)^j D_j.
~~~

The number of boundaries is at most $j$, absorbed by increasing $C$. Otherwise some block has norm at least $\sqrt W/2$. Indeed if $W>0$ take the first boundary including the last endpoint at which the prefix norm reaches $\sqrt W/4$. The suffix has norm below $\sqrt W/4$, so the prefix has norm at least $3\sqrt W/4$, giving the assertion by subtraction.

Recursively split each block into halves with lengths differing by at most one. Put $r=19/20$. Starting with the block just found, at depth $d$ the current interval has norm at least $r^d\sqrt W/2$. If both children have norm at least $(1-r)r^d\sqrt W/2$, stop. Otherwise one child has norm at least $r^{d+1}\sqrt W/2$ by the triangle inequality, and we continue there.

For a stop at depth $d$ with children $L,R$, we have $a_L\le C2^{-d}$ since intervals here have length at most $\lceil b/2^d\rceil$ and have at least two positions. By (11) the contribution to $\mathbb E W^{2j}$ from all such stops is at most

~~~math
          j2^d \left(\frac{C j}{hm}\right)^j
                              \left(\frac1{2r^4}\right)^{dj} D_j .
~~~

The sum in $d$ is bounded by $(C'j/(hm))^j D_j$, since $2(2r^4)^{-2}<1$. If we reach a singleton at depth $d\le\lceil\log_2 b\rceil$, its squared norm is exactly $1/(mb)$, so $W\le4r^{-2d}/(mb)\le C/m$ as $\log_2(r^{-2})<1$. Use $W^{2j}\le(C/m)^j W^j$ there. This completes the bound when $j\ge2$.

Finally, by log convexity of the moments $D_k$, for every $j\ge\max(2,\lceil m/b\rceil)$ we have

~~~math
                   \frac{D_j}{D_{j-1}}\le
             \left(\frac{D_{2j}}{D_j}\right)^{1/j}\le\frac{Cj}{hm} .
~~~

When $m=b$ take $j=2$ here to get $D_2/D_1\le2C/(hm)$. Also $D_1/D_0=1/b$. This proves (1) in the last case.
