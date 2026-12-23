# Two explicit polynomials for the Abel sum of binary counts

## A deterministic map on triples

At an $n^3$-bit prime $p$ take $x$ of order at least $n^3$ minimizing the binary count on the first $n$ powers over all these inputs. Write

~~~math
         A_v=\sum_{a=0}^{v-1}\{0,x^a\},\quad S_v=\ln|A_v|,
     \qquad A=A_n,\quad S=S_n,\quad s=r(n)=S/n,\quad Z=2S-S_{2n}.
~~~

All counts below use distinct values. We give two fixed signed words, supported at the two ends of $[0,n)$, that work at **every** minimizing input.

For powers of two use the Rudin–Shapiro recursion

~~~math
 \begin{aligned}
       P_1&=Q_1=1,
       \\ P_{2k}&=P_k+T^k Q_k,\qquad Q_{2k}=P_k-T^k Q_k .
 \end{aligned}
~~~

For $2k\le n$, write $`P_k^*(T)=T^{k-1}P_k(1/T)`$ and similarly for $`Q_k^*`$. Use

~~~math
        U=P_k+T^{n-k}Q_k^*,\qquad V=Q_k-T^{n-k}P_k^* .
~~~

They have coefficients $\pm1$ on $[0,k)$ and $[n-k,n)$ with zeros elsewhere. Define

~~~math
 \begin{aligned}
     C_k&=\#\{(a+U(x)c,b+V(x)c): a,b,c\in A\},
     \\ C(h)&=\#\{(a+x^h c,b):a,b,c\in A\}
               =|A+x^h A|\,|A|\qquad(1\le h\le n),
     \\ R_k(h)&=\ln(C_k/C(h)).
 \end{aligned}
~~~

The two outputs share the same third input. In particular $`C_k\le |A|^3`$. The size of this deficit controls the comparison.

Use the [winning unit](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#a-direction-estimate-at-every-intervening-width) $\alpha$ reducing to $x$, with minimal polynomial $P$, degree $d$, log Mahler measure $H$, field $K=\mathbb Q(\alpha)$ and polynomial discriminant of absolute value $\Delta$. Write $X=S-nH$ and $`i=\lfloor\log_2 n\rfloor`$.

**Theorem.** For all sufficiently large $n$ with $s$ sufficiently small and some absolute $\eta>0$, every allowed $k$ satisfies

~~~math
  \boxed{\displaystyle
       0\le 3S-\ln C_k
        \le \left(X-\tfrac12 d\ln k\right)_+
                     +O(s^\eta Z+kH).}                                \tag{1}
~~~

One can use either of the following consequences.

* For the Abel comparison choose $k$ from $n$ alone, as the largest power of two at most $n\exp(-\sqrt{\ln n})$. Then simultaneously for all $h$,

~~~math
       \boxed{\displaystyle
         R_k(h)=2S-S_{n+h}
           +O\left(s^\eta Z+\frac X{\sqrt i}+\frac S{i^2}\right).}      \tag{2}
~~~

  The errors after division by $S$ are summable over the [whole mesh](#recovering-the-abel-sum) with a power saving. The same $`C_k`$ works for every delay at that input.
* Fix any $`0<\theta<1`$ and take $k$ the largest power of two at most $n^\theta$. If uniform exponential growth fails there are [selected lengths](#arbitrarily-small-positive-powers-of-the-length) with $s\to0$ such that every minimizing input satisfies

~~~math
                  \boxed{\displaystyle
                  R_k(n)\ge(\theta-o(1))Z.}                           \tag{3}
~~~

  Thus both polynomials can be supported on just $2\lfloor n^\theta\rfloor$ sites each, or fewer. For instance at $\theta=1/2$, a uniform upper estimate $`C_k\le C(n)e^{Z/3}`$ at even one minimizing input per sufficiently large small-rate length would settle uniform growth.

## The simultaneous height of the two coefficients

On the unit circle the recursion gives $`|P_k|^2+|Q_k|^2=2k`$. Thus

~~~math
     P_k P_k^*+Q_k Q_k^*=2k T^{k-1}.
~~~

In particular the following two identities hold over the integers, including the entire intervening gap,

~~~math
        U P_k^*+V Q_k^*=2k T^{k-1},\qquad
             U Q_k-V P_k=2k T^{n-1}.                                  \tag{4}
~~~

For $z\ne0$ write $`\lambda=\ln^+|z|`$. On the closed unit disk the four shorter polynomials are bounded in modulus by $\sqrt{2k}$ by the maximum modulus principle. Using reversal outside the disk gives the bound $\sqrt{2k}e^{(k-1)\lambda}$ everywhere. Apply the first identity for $`|z|\le1`$ and the second otherwise. We obtain

~~~math
   \ln\max(|U(z)|,|V(z)|)
         \ge n\lambda+\tfrac12\ln(k/2)-k\big|\ln|z|\big|.
~~~

The argument of the logarithm is positive by (4). Summing over the embeddings and using that $\alpha$ is a unit proves

~~~math
           H_K(1,U(\alpha),V(\alpha))
                   \ge nH+\tfrac12 d\ln(k/2)-2kH ,                    \tag{5}
~~~

where $`H_K`$ denotes logarithmic projective height multiplied by the field degree.

Apply the [matrix height inequality (1)](the-height-of-a-matrix-on-a-common-intersection.md#a-bound-for-all-linear-readings) with the ordinary binary set, so $q=1$ and no simplicity assumption is needed. The row matrix

~~~math
                     \begin{pmatrix}
                          1&0&U(\alpha)
                          \\ 0&1&V(\alpha)
                     \end{pmatrix}
~~~

has rank two and its full-sized minors are $1,V(\alpha),-U(\alpha)$. The partition on triples lifts exactly. Indeed a difference of two outputs has degree less than $2n$ in $\alpha$ and coefficient one-norm at most $n(1+2k)$. If nonzero, its log absolute norm is at most $`2nH+d\ln(n(1+2k))<\ln p`$, preventing a new equality at the prime. Thus

~~~math
       \ln C_k\ge 2S+\min(S,H_K(1,U(\alpha),V(\alpha)))-O(s^\eta Z).
~~~

Now $d\ll s^\eta Z$ by the [ordinary rank estimate](fair-binary-perturbations-on-a-sparse-list-of-sites.md#from-the-embedding-bounds-to-lines-in-the-prime-cycle), after decreasing $\eta$. This proves (1).

## Choosing the block size

An optional discriminant bound is

~~~math
      X\le \tfrac12 d\ln n + \tfrac12\ln\binom nd
                      -\tfrac12\ln\Delta+d\ln2 .                      \tag{6}
~~~

Indeed retain the full determinant of the embedding map in the [remainder volume argument](fair-binary-perturbations-on-a-sparse-list-of-sites.md#the-ordinary-count-and-the-radial-lengths). At each embedding $\sigma$ the row of the first $n$ powers has norm at most $`\sqrt n\max(1,|\sigma\alpha|)^n`$, giving (6). Consequently any dyadic $k$ with $2k\le n$ and $k\ge 4\exp(1)n^2/(d\Delta^{1/d})$ makes the positive part in (1) zero. The universal choices below do not use $\Delta$.

For (2), if $`d<n/i^8`$ then $X\le d\ln(1+2n)\ll S/i^2$ by integral norm packing and $s\gg i^{-3}$. Otherwise $\ln(2n/d)\ll\ln i$, so (6) gives $X\le\tfrac12d\ln n+O(d\ln i)$. If the positive part in (1) is nonzero, then $d\ll X/i$ since $\ln k=\ln n-\sqrt{\ln n}+O(1)$. Hence the positive part is $O(X/\sqrt i)$ in both cases of its sign in this degree range. Also $kH\le S\exp(-\sqrt{\ln n})$. Finally

~~~math
             \ln C(h)= S+S_{n+h}+O(s^\eta Z)                          \tag{7}
~~~

by $`A_{n+h}\subseteq A+x^h A\subseteq 2A_{n+h}`$ and the [alphabet comparison (5)](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#several-roots-and-their-common-cost). This proves (2).

## Recovering the Abel sum

Take $`s_i=r(2^i)`$, $`L_i`$ the smallest power of two at least $`s_i^{-\beta}`$ capped at $2^i$, $`h=2^i/L_i`$ and $n=2^i+jh$ for $`0\le j<L_i`$. Choose any winner separately at each length. Use the value of $k$ from (2) and define

~~~math
               W_i=\sum_{j=0}^{L_i-1}
                  \left(\frac{R_k(h)-S(1-h/n)}{S(1+h/n)}\right)_+.
~~~

For sufficiently small absolute $\beta>0$ and some absolute $\gamma>0$, at all sufficiently large $I$ with $`s_I`$ sufficiently small,

~~~math
 \boxed{\displaystyle
       \sum_{i\ge I}\left|W_i-\ln(s_i/s_{i+1})\right|
                          \ll s_I^\gamma .}                            \tag{8}
~~~

Use the [left endpoint comparison](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#recovering-the-rate-drops) and (2). The normalized errors $s^\eta Z/S$ have a summable tail there on decreasing the exponent of the majorant error to at most $\eta$ and choosing $\beta$ smaller still. Also $`\sum_{i\ge I}L_i/i^2\ll I^{3\beta-1}`$ since $`L_i\ll i^{3\beta}`$. For the term with $X$ use the [later trial (10)](fair-binary-perturbations-on-a-sparse-list-of-sites.md#the-comparison-over-all-lengths), with the notation there. It gives

~~~math
     X/S \le \sum_{j=i}^{i+a_i-1} B_j^*+O(P_{i+a_i}+i^{-2}),
                    \qquad a_i=\lceil3\log_2 i\rceil+2 .
~~~

Multiplying by $`L_i/\sqrt i`$ and summing, the terms from $`B_j^*`$ cost

~~~math
       O\left(\sum_{j\ge I} j^{3\beta-1/2}(\ln j) B_j^*\right)
                     =O\left(I^{3\beta-1/2}(\ln I)^2\right),
~~~

by the bound $O(\ln j)$ on the number of contributing indices $i$ and the same partial sum estimate as there. The shifted $P$ terms cost a power of $`s_I`$ since $`3\beta<1/2`$ and the shifted indices are distinct. The other bounds are also $`O(s_I^\gamma)`$ by $`s_I\gg I^{-3}`$. This proves (8).

Thus for $`|t|<1`$,

~~~math
      \sum_{i\ge I} W_i t^{i-I}
       =(1-t)\sum_{i\ge I}\ln(s_I/s_{i+1})t^{i-I}
          +E_I(t),\qquad \sum_{l\ge0}|[t^l]E_I|\ll s_I^\gamma .
~~~

Boundedness along any sequence of real radii tending to one would give uniform growth by positivity and the [transfer to the original prime size](a-power-error-in-the-abel-mean-at-the-original-prime-size.md#the-reciprocal-rate).

## Arbitrarily small positive powers of the length

Use the [selected endpoints](fair-binary-perturbations-on-a-sparse-list-of-sites.md#the-exceptional-fraction-at-selected-endpoints) under failure. There $Z\gg S/i^2$ and $d\gg n/i^6$. The [slope comparison (4)](the-extra-growth-for-two-coefficients-from-a-short-word.md#the-original-recurrence-and-a-shorter-prefix) and the [single nontorsion factor (4)](stable-degrees-on-long-intervals-of-the-ordinary-minimum.md#one-simple-nontorsion-factor-at-every-winner) give

~~~math
                  X=S-nH=(1+o(1))Z .
~~~

By (6), since $\ln(2n/d)\ll\ln i$, we have $X\le\tfrac12d\ln n+O(d\ln i)$. For $k$ as in (3), $\tfrac12d\ln k\ge(\theta-o(1))X$ and $kH\le n^{\theta-1}S=o(Z)$. Since $\ln C(n)=3S-Z$, (1) implies (3), uniformly for fixed $\theta$. In fact given any $`\theta_0<1`$, for $`1\le k\le n^{\theta_0}`$ dyadic we have

~~~math
     R_k(n)\ge
          \left(\frac{\ln k}{\ln n}-o(1)\right)Z
~~~

with a common absolute error relative to $Z$ tending to zero. This supplies a family of deterministic necessary inequalities. It leaves open the upper estimate needed to exclude the small-rate sequence.
