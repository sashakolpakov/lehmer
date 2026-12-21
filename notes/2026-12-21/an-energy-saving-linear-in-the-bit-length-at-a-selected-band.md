# An energy saving linear in the bit length at a selected band

## A finite bound from two tail probabilities

Let $p$ be an odd prime and $v_1,\ldots,v_n$ any elements of $\mathbb F_p$. Put

~~~math
 e_i(u)=\exp(2\pi\mathrm i u v_i/p),\quad
 T(u)=\sum_{i=1}^n e_i(u),\quad
 P(s)=\Pr_{u\ {\rm uniform}}\{|T(u)|\ge sn\},\quad
 f(s)=-n^{-1}\ln P(s).
~~~

For a nonempty set $A$ write $`\mathcal E(A)=\#\{(a,b,c,d)\in A^4:a+b=c+d\}`$. All logarithms are natural. Fix constants

~~~math
                 0\lt a\lt c\lt b<1,\qquad \lambda>0.
~~~

Suppose $g=f(c)>0$ is sufficiently small and $f(b)\ge(1+\lambda)g$. There is a threshold $a<s<b$, chosen solely from the tail probabilities, with $f(s)\le(1+\lambda/2)g$, such that the tail $`A_s=\{u:|T(u)|\ge sn\}`$ satisfies

~~~math
   \boxed{\displaystyle
     \ln\frac{|A_s|^3}{\mathcal E(A_s)}
                   \ge c_1 n g^2-C_1\ln(1/g).}                       \tag{1}
~~~

The constants depend only on $a,b,c,\lambda$. In fact the left side can be replaced by

~~~math
          \ln\frac{|B|^3}{\mathcal E(B)}+\ln\frac{|A_s|}{|B|}
                                           \quad(\varnothing\ne B\subseteq A_s).
~~~

Indeed in the proof below, include the second logarithm in $R$ and extract $D$ starting with $B$ instead of $A_s$. This gives the same two bounds on $D$. The same bound holds with $A_s$ replaced by $`\{u:sn\le |T(u)|\le bn\}`$ when $ng$ is sufficiently large.

For powers $v_i=x^{i-1}$, $p$ of bit length $n$ and order at least $n$, the logarithmic error is negligible. Indeed the [dissociated cosine estimate](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#a-test-using-two-fixed-bands) with $t$ sufficiently small in terms of $c$, together with the [lower bound (2) for the number of dissociated sites](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime), gives

~~~math
                   g\gg_c(\ln\ln n/\ln n)^3 .
~~~

Thus this gives a saving exponential in $n g^2$ even for arbitrarily large $n$ compared with $1/g$. The [degree bound from energy](additive-energy-on-every-large-subset-of-an-exponential-sum-band.md#an-upper-bound-at-the-original-prime) gives a different saving depending on $1/g$ alone.

## Choosing a point with control on both sides

Choose fixed $C>1/(c-a)$ and $0<\rho<\min(1,\lambda/2)$. First minimize $f(z)-Cg z$ on $[0,c]$, at $y$. Then minimize $f(z)-\rho g z$ on $[y,1]$, at $s$. The step function $f$ is lower semicontinuous since the defining events include equality. Comparing the first minimum with $c$ gives $y\ge c-1/C>a$. Since $f(y)\le g$, the second choice gives $f(s)\le(1+\rho)g$ and hence $s<b$. The inequalities at the two minima give

~~~math
  f(z)\ge
   \begin{cases}
       f(s)+Cg(z-s)&(0\le z\le s),
       \\ f(s)+\rho g(z-s)&(s\le z\le1).
   \end{cases}                                                       \tag{2}
~~~

For $y\le z\le s$ the second minimum even gives the first bound with $\rho$ in place of $C$. For $z<y$ combine the first bound at $y$ with this comparison between $y$ and $s$.

Put $M=n f(s)$, $X=\Re T$ and $h=\rho g/2$. Integrating the upper tail on the right of $s$ gives

~~~math
     \mathbb E\big[\mathbf1_{\{X\ge ns\}}e^{h(X-ns)}\big]
        \le e^{-M}\left(1+\int_0^\infty h e^{-(\rho g-h)z}\,dz\right)
        =2e^{-M}.                                                     \tag{3}
~~~

All expectations without a subscript are at uniform frequency unless the random variables are otherwise specified.

## Two ways to read the same observations

We prove (1) by contradiction along a sequence with $g\to0$ and

~~~math
       R=1+\ln(1/g)+\ln(|A_s|^3/\mathcal E(A_s))=o(ng^2).
                                                                         \tag{4}
~~~

Ruling out every such sequence gives the stated uniform constants. In particular $\ln(1/g)=o(ng^2)$.

As in the [energy extraction argument](additive-energy-on-every-large-subset-of-an-exponential-sum-band.md#using-energy-to-choose-the-degree), [Balog–Szemerédi–Gowers](https://arxiv.org/abs/2308.10245) gives a subset of $A_s$ of relative size $e^{-O(R)}$ with difference-set ratio $e^{O(R)}$. Keep a most populated angular sector for $T$ among $\lceil 2\pi/g\rceil$ equal sectors. Call the resulting set $D$. Thus

~~~math
             \ln(p/|D|)\le M+O(R),\qquad
             |D-D|\le e^{O(R)}|D|.
~~~

For uniform $Y$ on $D$ let $a_i=|\mathbb E e_i(Y)|$. Projection along the middle of the sector gives

~~~math
                           \sum_i a_i\ge (s-O(g^2))n.                 \tag{5}
~~~

Fix a small constant $\tau>0$, to be specified at the end. Put

~~~math
  I=\{i:a_i\ge\tau\},\quad V=[n]\setminus I,\quad
  m=|I|/n,\quad D_0=s-m,\quad
  U(u)=\sum_{i\in I}(1-\Re e_i(u)),\quad X_V(u)=\sum_{i\in V}\Re e_i(u).
~~~

We have $X=mn-U+X_V$. Denote the total deficiency on the first set and the mass on the second by

~~~math
               L=\sum_{i\in I}(1-a_i),\qquad B=\sum_{i\in V}a_i.
~~~

In particular (5) implies $B\ge nD_0+L-O(ng^2)$.

Fix an arbitrarily large constant $K$. Observe a fixed number $r$ of noisy copies of $Y$,

~~~math
                     Z=(Y+N_j)_{j=1}^r ,
~~~

where the $N_j$ are independent uniform on $D$, independent also of $Y$. Write $b_i=\mathbb E|\mathbb E(e_i(Y)\mid Z)|$. We claim that for a sufficiently small fixed $\tau$ depending on $K$, and then a sufficiently large fixed $r$, one has

~~~math
 \boxed{\displaystyle
       b_i\ge K a_i\ (i\in V),\qquad
       1-b_i\le (1-a_i)/K\ (i\in I),\qquad
       \ln p-\mathsf H(Y\mid Z)\le M+O_K(R).}                        \tag{6}
~~~

For the entropy bound, each reading has entropy at most $\ln|D+D|\le\ln|D|+O(R)$ by [Plünnecke–Ruzsa](https://arxiv.org/abs/1101.3507), and together they have conditional entropy $r\ln|D|$ given $Y$. For the strong coefficients, project $e_i(Y)$ onto the complex observable $\sum_{j=1}^r e_i(Y+N_j)$. The inner product has modulus $r a_i$, and the observable has mean square $r+r(r-1)a_i^2$. Hence

~~~math
    b_i\ge\mathbb E|\mathbb E(e_i(Y)\mid Z)|^2
         \ge \frac{r a_i^2}{1+(r-1)a_i^2}.
~~~

The deficit from one is at most $2(1-a_i)/(r\tau^2)$ on $I$.

For a weak coefficient use the absolute value of the conditional mean directly. It bounds the real correlation of $e_i(Y)$ with any estimator of modulus at most one based on $Z$ and independent randomness. Use only the first $l$ readings, with $l$ fixed before $\tau$. Rotate each observed phase by the negative argument of $\mathbb E e_i(N_j)$, then independently multiply it by a random point on the unit circle of density $1+\Re v$ relative to Haar probability. The zero coefficient needs no estimate. Given $Y$, these $l$ points have the law of $e_i(Y)$ times independent points with density $1+a_i\Re v$. This follows by conditioning on the original noise and averaging the density of the additional rotation.

Use the direction of the sum of the $l$ points as estimator, taking zero at zero. If $v_j$ are independent Haar points and $S=\sum_{j=1}^l v_j$, the real correlation is

~~~math
 \mathbb E\left[\frac{\Re S}{|S|}\prod_{j=1}^l(1+a_i\Re v_j)\right]
       =\frac{a_i}2\mathbb E |S|+O_l(a_i^2).
~~~

The constant term vanishes, and the linear term follows by rotation invariance. Since $\mathbb E|S|^2=l$ and $\mathbb E|S|^4=2l^2-l$, Hölder gives $\mathbb E|S|\ge\sqrt{l/2}$. Take $l$ large enough that the linear coefficient is at least $2K$, then choose $\tau$ small enough to absorb the remainder. Taking $r\ge l$ sufficiently large proves (6). Neither $l$ nor $r$ has to grow as $g$ decreases.

## Lower bounds for a weighted average

Take $z=4Cg$ and use $h=\rho g/2$ from (3). Put

~~~math
        Z_t=\mathbb E e^{-tU},\qquad
        W=\mathbb E e^{-zU+h X_V}.
~~~

For either average, allowing an arbitrary rotation of each character inside the real parts can only decrease its value. This is the [phase removal inequality](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#two-inputs-to-the-count), obtained by expanding in characters and removing phases by the triangle inequality. For each value of the observations in (6), choose the rotations making all conditional means real and nonnegative. Apply the relative entropy inequality to the conditional law of $Y$ with these rotations. Explicitly, for every function $F$ on the cycle and every law $\nu$,

~~~math
            \ln\mathbb E e^F\ge \mathbb E_\nu F+\mathsf H(\nu)-\ln p .
~~~

After averaging the resulting inequalities over the observations and using (6), we obtain

~~~math
 \begin{aligned}
              \ln Z_z &\ge -M-O_K(R)-zL/K,
              \\ \ln W   &\ge -M-O_K(R)-zL/K+h K B .
 \end{aligned}                                                       \tag{7}
~~~

There is a second lower bound on $W$. The exponential of each positive cosine has a Fourier series with nonnegative coefficients. Retain the constant term of every factor over $V$, at least $1+h^2/4$ by expanding the two conjugate exponentials. All other terms make a nonnegative total contribution after multiplication by $e^{-zU}$ and averaging. Thus

~~~math
             \ln W\ge -M-O_K(R)-zL/K+(1-m)nh^2/5                     \tag{8}
~~~

for sufficiently small $g$.

## Upper bound from the two tail slopes

Put $w=z-h>2Cg$. Under the probability with density $e^{-wU}/Z_w$, the mean of $X_V$ is nonnegative by the same Fourier positivity. As $X_V\le n$, the event $`F=\{X_V\ge -g^2n\}`$ has probability at least $g^2/(1+g^2)$ under that law. On $`F\cap\{U\le t\}`$ we have $X\ge mn-g^2n-t$. Therefore

~~~math
 \begin{aligned}
  \frac{g^2}{1+g^2} Z_w
       &\le\mathbb E[\mathbf1_F e^{-wU}]
       \\ &\le \int_0^\infty w e^{-wt}
                      \Pr(X\ge mn-g^2n-t)\,dt
       \\ &\le 2\exp\big(-M+Cgn((D_0)_++g^2)\big).
 \end{aligned} \tag{9}
~~~

For the last inequality bound the probability by $\exp(-M+Cg(n(D_0)_++ng^2+t))$ by (2) and monotonicity. This also covers a negative threshold since $f(0)=0$. The remaining integral is $w/(w-Cg)<2$.

Using $X_V=X-ns+nD_0+U$, split at $X=ns$ and apply (3) on the upper part. On the lower part drop $e^{h(X-ns)}$. We obtain

~~~math
 \begin{aligned}
    W&\le e^{hnD_0}\big(2e^{-M}+Z_w\big),
    \\ \ln W&\le -M+hnD_0+Cgn(D_0)_++o(ng^2).
 \end{aligned} \tag{10}
~~~

Here (4) absorbs the logarithmic cost from (9).

Compare (7) with (10), write $u=\rho/2$ and divide by $g$. By (5),

~~~math
 \begin{aligned}
       uK B
          &\le unD_0+Cn(D_0)_++4CL/K+o(ng)
          \\ &\le (u+C)B-(u-4C/K)L+o(ng).
 \end{aligned}
~~~

Choose $K$ so that $uK>u+C$ and $4C/K<u$. It follows that $B+L=o(ng)$. Then $nD_0\le B-L+O(ng^2)$ and the first inequality together give $D_0=o(g)$. Now (8) and (10) imply $(1-m)u^2/5\le o(1)$, which is impossible since $m=s+o(1)\le b+o(1)$. This contradiction proves (1). For the band version the excluded tail is at most $P(s)\exp(-\lambda gn/2)$, so the size changes by at most a factor two eventually and the energy cannot increase.

## Allowing small errors in the slopes

We record a consequence needed for limits of tail probabilities. Suppose (2) holds with $-o(g^2)$ added to both lower bounds along a sequence of thresholds $s\in[a,b]$. Here $0<g\le1$ is any scale, $C>1$ and $0<\rho<1$ are fixed and $ng^2/\ln n\to\infty$. Then

~~~math
                      \ln\frac{|A_s|^3}{\mathcal E(A_s)}
                                  \gg_{a,b,C,\rho} n g^2 .            \tag{11}
~~~

To see this, in the contradiction argument replace $1+\ln(1/g)$ in (4) by $1+\ln n$ and use sectors of angular width at most $1/n$. The $O(g^2)$ in (5) becomes $O(1/n^2)$. In (9) use $X_V\ge-1$ with tilted probability at least $1/(n+1)$ and replace the threshold loss $g^2n$ by one. Both (3) and (9) gain at most $o(ng^2)$ in their logarithms from the errors in (2). Thus (10) and the final contradiction are unchanged. The constant-term estimate in (8) holds throughout $h\le1/2$.

## The remaining power of the rate

For clarity fix $a=1/8$, $c=1/4$, $b=1/2$ and $\lambda=1/2$. In the minimizations take $C=16$, $\rho=1/8$, using the least minimizer in each tie. For powers modulo an $n$-bit prime with $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$, it suffices to improve the saving from $ng^2$ to $ng$ at this selected threshold, for sufficiently small $g$ and sufficiently large even $n$ with $f(b)\ge(1+\lambda)g$.

Indeed if uniform exponential growth fails, the [half-bit construction](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#attaining-the-boundary-under-failure) gives inputs with $\Delta\to0$, $k/n\to0$. On them the [band count](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#from-a-laplace-estimate-to-actual-frequencies) gives $ng\sim k(\ln2)/8$ and $f(b)/g\to2$. For every $s\in[a,b]$ at once,

~~~math
              \ln\frac{|A_s|^3}{\mathcal E(A_s)}
                                 \ll k\Delta .                       \tag{12}
~~~

To check uniformity, in the [construction of a small sumset inside the band](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#addition-within-a-single-band) take two multiples, replacing $n/4$ by $sn$ and the upper endpoint $n/3$ by $3n/4$. The fixed margin $n/4$ suffices throughout. One obtains a subset of log size $\ln p-sk(\ln2)/2+O(k\Delta)$ and log doubling ratio $O(k\Delta)$. The upper count for the full tail by the mesh of directions has the same main term and error uniformly. Cauchy–Schwarz proves (12). Thus a saving of order $ng$ at the selected threshold contradicts (12). Estimate (1) still allows $\Delta$ of order $k/n$.
