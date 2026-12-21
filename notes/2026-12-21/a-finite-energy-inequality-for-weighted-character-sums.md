# A finite energy inequality for weighted character sums

## One scalar test

Let $G$ be a finite abelian group, written additively, with uniform probability. Take characters $\chi_i$ with complex values of modulus one and weights $w_i\ge0$ for $1\le i\le n$. Define

~~~math
  X=\sum_i w_i\Re\chi_i,\qquad
  L(h)=\ln\mathbb E e^{h X},\qquad
  F_D(z)=-\ln\mathbb E\exp\left(-z\sum_{i\in D}w_i(1-\Re\chi_i)\right).
~~~

For any $t>0$ put

~~~math
  d(t)=\max_{D\subseteq [n]}\left(t\sum_{i\in D}w_i-F_D(2t)\right).
~~~

The empty set gives zero. Below we give a single interval test that makes $d(t)=0$ for geometric progressions.

Take any nonempty $A\subseteq G$, any $v$ with $X\ge v$ on $A$ and any $h>0$. Write

~~~math
 \begin{aligned}
  \mathcal E(A)&=\#\{(a,b,c,d)\in A^4:a+b=c+d\},
  \\ M&=\ln(|G|/|A|),\qquad R=\ln(|A|^3/\mathcal E(A)),
  \\ B_h&=M-hv+L(h).
 \end{aligned}
~~~

Jensen on $A$ gives $B_h\ge0$. There is an absolute constant $C$ such that

~~~math
        \boxed{t v-M\le d(t)+C(1+t/h)(R+B_h).}                         \tag{1}
~~~

There is no error depending on the number of characters or the size of the group. In particular if $h=t$ and $d(t)=0$, then $R+B_t\gg L(t)$. Every set close to attaining the exponential moment bound at that parameter has an exponential saving in its normalized additive energy.

The same assertion holds if every point of $A$ has value at least $v$ in a fixed projection of the weighted complex sum. More generally the characters in the hypothesis on $A$ can have arbitrary fixed unit phases. Keep $L$ and $F_D$ unrotated.

## From energy to a set of characters

We first prove (1) with $1+R$ in place of $R$. The [Balog–Szemerédi–Gowers theorem](https://arxiv.org/abs/2308.10245) gives a set $S\subseteq A$ with $\ln(|A|/|S|)=O(1+R)$ and $\ln(|S-S|/|S|)=O(1+R)$. The assumption on $A$ holds throughout $S$.

For $Y$ uniform on $S$ put $a_i=|\mathbb E\chi_i(Y)|$. We have $\sum_i w_i a_i\ge v$. Observe a fixed number $r$ of sums $Y+Y_j$ with independent copies $Y_j$ of $Y$ independent also of $Y$ itself. Write $Z$ for all observations and $b_i=\mathbb E|\mathbb E(\chi_i(Y)\mid Z)|$. Then for an absolute $c>0$ and an absolute choice of $r$,

~~~math
      b_i\ge a_i+c\min(a_i,1-a_i),\qquad
      \ln |G|-\mathsf H(Y\mid Z)\le M+O(1+R).                        \tag{2}
~~~

These are the [two observation estimates](an-energy-saving-linear-in-the-bit-length-at-a-selected-band.md#two-ways-to-read-the-same-observations) with $K=2$. Their proofs use just the character identity and the bound on $|S+S|$ from [Plünnecke–Ruzsa](https://arxiv.org/abs/1101.3507), so apply in $G$. Explicitly, for small $a_i$ the randomized rotation estimator there gives a correlation at least $2a_i$. Above the fixed cutoff $\tau$ the projection bound gives $1-b_i\le 2(1-a_i)/(r\tau^2)$. The entropy of the observations is at most $r\ln |S+S|$, while given $Y$ it is $r\ln|S|$.

For each observation rotate the characters so that their conditional means are nonnegative real. The log integral with these phases is at most $L(h)$ by [Fourier positivity](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#two-inputs-to-the-count). Apply the entropy inequality to the conditional law and average. This gives

~~~math
     L(h)\ge h\sum_i w_i b_i-M-O(1+R).
~~~

Thus for $`D=\{i:a_i\ge1/2\}`$,

~~~math
       \sum_{i\notin D}w_i a_i+\sum_{i\in D}w_i(1-a_i)
                                  \ll (1+R+B_h)/h .                  \tag{3}
~~~

Next rotate the characters on $D$ by the arguments that make their means on $S$ nonnegative. Fourier positivity and Jensen on $S$ give

~~~math
        F_D(2t)\le M+O(1+R)+2t\sum_{i\in D}w_i(1-a_i).
~~~

Since $v\le\sum_{i\in D} w_i+\sum_{i\notin D}w_i a_i$, this proves the preliminary inequality.

Apply the preliminary inequality to $A^k$ on $G^k$, with the sum of the $k$ copies of $X$ on separate coordinates and threshold $kv$. The quantities $M,R,L(h),B_h,d(t)$ are all multiplied by $k$. In particular the maximum defining $d(t)$ separates over the copies. Divide by $k$ and let $k$ increase. This proves (1).

## A weighted four-variable consequence

Let $u_1,u_2,u_3$ be independent uniform elements of $G$ and $u_4=-u_1-u_2-u_3$. With the unrotated sum $X$, put

~~~math
        L_4(3t)=\ln\mathbb E\exp\left(\frac{3t}4
                                      \sum_{j=1}^4 X(u_j)\right).
~~~

Then

~~~math
       \boxed{c L(t)-C d(t)\le 3L(t)-L_4(3t)\le 3L(t)}                \tag{4}
~~~

with absolute $c>0$ and $C<\infty$. In particular there is a fixed fractional saving over the logarithm of the usual Young bound if $d(t)=0$. The upper bound follows from Jensen and nonnegative mean.

For the lower bound work on $G^k$ with the sum $X_k$ of the $k$ copies. Partition its range into intervals of length one. There are $O_X(k+1)$ pieces. For a nonempty level set $A$ with lower endpoint $v$, use $M,R$ for that set on $G^k$. Taking $h=t$ in (1) gives

~~~math
         B_t+R\ge c k(L(t)-d(t)),\qquad B_t=M-tv+k L(t).
~~~

For functions on $G^k$ use normalized Fourier coefficients. For the indicator of this level set,

~~~math
            \sum_\xi|\widehat{\mathbf1_A}(\xi)|^4
                           =\mathcal E(A)/|G|^{3k}=e^{-3M-R}.
~~~

The joint probability of four prescribed level sets under the sum constraint is at most the product of the fourth roots of these quantities, by Fourier expansion and Hölder. Each leg, including its exponential weight, therefore contributes at most

~~~math
      \exp\left(\frac{3t(v+1)-3M-R}4\right)
        \le\exp\left(\frac{3kL(t)+3t-c k(L(t)-d(t))}4\right).
~~~

Sum over the polynomial number of choices, take logarithms, divide by $k$ and pass to the limit. The left side before division was $kL_4(3t)$, proving (4).

## One interval test in a prime cycle

Take an odd prime $p$, $x\ne0$ modulo $p$, $\chi_i(u)=\exp(2\pi\mathrm i ux^i/p)$, unit weights and indices from $0$ through $n-1$. Use $F_j(z)$ for the cost of the first $j$ positions, allowing $j>n$ by continuing the progression. For any $b\ge1$ we have

~~~math
        \boxed{d(t)\le n\left(t-\frac{F_{n+b}(2t)-F_n(2t)}b\right)_+.}       \tag{5}
~~~

Indeed the [nonnegative cosine covariances](intervals-and-selected-powers-at-the-half-bit-bound.md#positive-correlations-and-the-interval-estimates) imply that the cost of adding a site weakly decreases when other sites have already been added. Insert $D$ in increasing order. At each step the cost is at least the cost with the preceding $n$ sites already present, including negative indices if needed. By scaling the frequency this is $F_{n+1}(2t)-F_n(2t)$. The successive increments decrease by the same argument. Their average over the next $b$ steps thus gives a lower bound on every cost in the insertion of $D$. Taking the maximum proves (5).

In particular whenever the average increment is at least $t$, (4) needs only the two exponential moments at width $n$. This is an exact test at the given prime.
