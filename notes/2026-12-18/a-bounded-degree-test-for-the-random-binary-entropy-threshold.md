# A bounded degree test for the random binary entropy threshold

Take $g_j=x^j$ in an odd prime cycle, with $x\ne0$. The argument works for any sequence of steps in a finite abelian group for which shifting a set of indices preserves its sum distribution up to a group automorphism. Write $L=\ln2$, $a\to0$ and $M=aN\to\infty$.

On an interval of length $n$ retain sites independently at rate $ta$ for $0\le t\le2$. On the retained sites take independent fair bits. For a fixed mask $I$ let $F(I)$ be the Shannon entropy in nats of their sum. Write $h_n(t)=\mathbb E_I F(I)$. Set $r=\lfloor N/4\rfloor$. Our only size assumptions, both at **one density**, are

~~~math
          h_N(2)=aN+o(M),\qquad h_r(2)=ar+o(M).                       \tag{1}
~~~

In particular we impose no conditions on conjugate angles or on the number of large conjugates. Below we give sufficient conditions for (1) in terms of the critical moment and support.

## Predicting one bit twice

Take an interval of length $2r+1$. Always retain the middle site, with index $i$. At each other site choose independently one of three states, absent, retained with bit zero, or retained with bit one, with probabilities $1-ta,ta/2,ta/2$. Denote this product input by $\omega$.

**Set the middle bit to one** and take the resulting ordinary sum. Among *all* binary words on this mask with that sum, let $P_+$ be the proportion with middle bit one. Put

~~~math
                       U_t(\omega)=2P_+-1 .
~~~

To form $\omega'$ keep each entire site state of $\omega$ with probability $\rho$ and redraw it independently otherwise. The choices at different sites are independent. Define

~~~math
 \begin{aligned}
     K_\rho&=\int_0^2
           \mathop{\mathrm{Cov}}\big(U_t(\omega),U_t(\omega')\big)\,dt,

     \\ \Delta&=1-h_N(1/L)/M .
 \end{aligned}
~~~

Here $0\le\Delta\le1$ by the bound of $L$ per bit. The covariance is at fixed $t$. Both scores use a planted one in the middle.

**Theorem.** Under (1) the following are equivalent.

1. $\Delta\to0$.
2. For a random permutation of the $N$ sites and its initial sets $I_s$, $F(I_s)=\min(sL,M)+o(M)$ simultaneously for $0\le s\le2M$, up to any fixed positive tolerance times $M$ with exponentially small probability of failure.
3. $K_\rho\to0$ for one fixed $0<\rho<1$.
4. At every fixed degree $D$, the squared norm of the projection of $U_t-\mathbb E U_t$ on polynomials of degree at most $D$ in the site indicators, integrated from zero to two, tends to zero.

If assertion 3 holds for one $\rho$, it holds for every fixed $0<\rho\le1$. The polynomials in assertion 4 can use both the retention indicator and the indicator of a retained one at each site. Coefficients may depend on $t$ and the whole list of steps.

More precisely, write $W_{\le D}(t)$ for the squared norm in assertion 4. Then

~~~math
 \boxed{\displaystyle
     \frac{\Delta^2}{2L^2}-\frac2{D+1}-o(1)
        \ \le\ \int_0^2 W_{\le D}(t)\,dt
        \ \le\ 4\Delta+o(1) .}                                      \tag{2}
~~~

The covariance at any $\rho$ in $(0,1]$ satisfies

~~~math
        \rho^D\int_0^2 W_{\le D}(t)\,dt
            \ \le\ K_\rho\ \le\ 4\Delta+o(1).                        \tag{3}
~~~

Thus a fixed deficit at the threshold forces a positive correlation even between scores from two masks sharing an arbitrarily small fixed fraction of their input states. A degree $O(1/\Delta^2)$ already detects a fixed deficit. In the sharp case, the lower bound on the entropy in assertion 2 also gives that many nats of log support. The support has the same leading term if each mask in that range has at most $\exp(M+o(M))$ sums.

## Obtaining the hypotheses from counts

Let $Z_N(a/2)$ sum $(a/2)^{|v|}$ over signed words $v$ with digits $0,1,-1$ and reading zero, counting occupied sites in $|v|$. If its logarithm is $o(M)$, the lower bounds in (1) follow. Indeed, at retention rate $2a/(1+a)$ the mean binary collision probability on length $n$ equals $(1+a)^{-n} Z_n(a/2)$ by expanding the bit differences. Shannon entropy dominates collision entropy. Apply Jensen, $Z_n(a/2)\le Z_N(a/2)$ for $n\le N$, and monotonicity in the retention rate.

For either length $n$ in (1), a cap $`\ln|\mathrm{supp}\,S_I|\le an+o(M)`$ for all $|I|\le3an$ suffices for the upper bound, where $S_I$ is the binary sum on $I$. The excess from larger masks is negligible by the binomial tail and $F(I)\le L|I|$. Alternatively, at each length one can use a set of frequencies of relative size at least $\exp(-an-o(M))$ on which the average cosine is $1-o(1)$ by the [entropy bound from characters](entropy-at-shorter-widths-and-disjoint-returns-at-prescribed-densities.md#an-entropy-upper-bound-from-a-set-of-characters). Taking rate $2a$ in place of $2a/(1+a)$ changes the entropy by $O(a^2 n)$ by coupling. The [shortening theorem](shortening-the-interval-without-a-doubled-critical-moment.md#main-conclusion) supplies these shorter events under its hypotheses with $H\sim a$. Another sufficient condition is the [doubled moment estimate](entropy-at-shorter-widths-and-disjoint-returns-at-prescribed-densities.md#what-the-scale-r-controls).

## One middle site controls the mean

At a specified site of an interval, plant an extra independent fair bit, with sign $X=2B-1$. The other sites still use retention rate $ta$. Let $d_i^{(n)}(t)$ be the mean mutual information of $X$ with the sum, given the mask, divided by $L$. This is the expected increment of $F(I)$ upon adding that site, divided by $L$, since conditioning on the bit merely translates the sum on the other sites. Hence $0\le d_i^{(n)}\le1$. Each is nonincreasing with respect to adding other sites or increasing the retention rate by data processing. For their mean $d_n(t)$ over sites, differentiation of the product mask law gives

~~~math
                   h_n'(t)=anL\,d_n(t).
~~~

Write $d(t)$ for the normalized information at the middle of length $2r+1$. Then

~~~math
     d(t)\le d_r(t),\qquad
     d_N(t)\le (1-2r/N)d(t)+(2r/N)d_r(t).                              \tag{4}
~~~

Indeed every site of a length $r$ interval can be placed at the middle of length $2r+1$ by translation, then the extra sites only decrease the information. Conversely the interior $N-2r$ sites at length $N$ have at least $r$ neighbors on either side. For the other sites use their own initial or final length $r$ intervals as the smaller context before averaging.

By (1) the integrals of $d_r$ and $d_N$ from zero to two both tend to $1/L$. Since $d_r-d_N\ge(1-2r/N)(d_r-d)\ge0$, we have

~~~math
       \int_0^2 |d_N(t)-d(t)|\,dt=o(1).
~~~

Thus, with $`t_*=1/L`$,

~~~math
   \int_0^{t_*}(1-d(t))\,dt=\Delta/L+o(1),\qquad
   \int_{t_*}^2 d(t)\,dt=\Delta/L+o(1).                               \tag{5}
~~~

This use of translation matters. An average of sharp transitions at different densities could otherwise give a gradual change.

By monotonicity of $d$, multiply the first integral in (5) by $`d(t_*)`$ and the second by $`1-d(t_*)`$ to get a lower bound on $\int d(1-d)$. Their unweighted sum gives an upper bound. Therefore

~~~math
        \Delta/L-o(1)\le \int_0^2 d(t)(1-d(t))\,dt
                                      \le 2\Delta/L+o(1).              \tag{6}
~~~


## The posterior score and its variance

In the fair middle-bit experiment put $U=\mathbb E[X\mid I,S_I]$. Its conditional law at $X=1$ is exactly that of $U_t$. Complementing every retained bit interchanges the two values of $X$ and negates $U$. Consequently

~~~math
     R(t):=\mathbb E[U^2]=\mathbb E[XU]=
                    \mathbb E U_t=\mathbb E U_t^2,\qquad
     \mathop{\mathrm{Var}}(U_t)=R(t)(1-R(t)).                           \tag{7}
~~~

With $h_2$ the binary entropy in nats, we have $d=1-\mathbb E h_2((1+U)/2)/L$. We use

~~~math
   \frac{u^2}{2L}\le 1-\frac{h_2((1+u)/2)}{L}\le u^2,\qquad
          h_2((1+u)/2)\le L\sqrt{1-u^2} \quad (-1\le u\le1).
~~~

For the first two inequalities expand $L-h_2((1+u)/2)$ in even powers. The coefficients $1/(2j(2j-1))$ for $j\ge1$ sum to $L$. For the last, put $u=\tanh v$ with $v\ge0$ by symmetry and continuity. The difference $L/\cosh v-h_2((1+\tanh v)/2)$ has derivative $(v-L\sinh v)/\cosh^2 v$. This changes sign once from positive to negative on $v>0$, and the difference is zero at both endpoints.

It follows that $R/(2L)\le d\le R$ and $1-d\le\sqrt{1-R}$. In particular

~~~math
           (d(1-d))^2\le R(1-R)\le 2L d(1-d).
~~~

Using (6) and Cauchy–Schwarz on the interval of length two gives

~~~math
      \frac{\Delta^2}{2L^2}-o(1)\le
                  \int_0^2 R(t)(1-R(t))\,dt\le4\Delta+o(1).            \tag{8}
~~~

## Why the low degrees suffice

At each other site $j$, use an orthonormal basis consisting of the constant one and two centered functions on the three states, for fixed $t>0$. Take products over the sites. Let $W_k(t)$ sum the squares of the coefficients of $U_t$ on basis products with exactly $k$ nonconstant factors. A one-site function is affine in its two indicators. Thus $W_{\le D}(t)=\sum_{1\le k\le D}W_k(t)$. By (7),

~~~math
                     \sum_{k\ge1}W_k(t)=R(t)(1-R(t)).
~~~

The key derivative estimate is

~~~math
             \boxed{\displaystyle
                  \sum_{k\ge1} k W_k(t)\le -t R'(t).}                \tag{9}
~~~

To prove this, let $R_{-j},R_{+j}$ denote the fair experiment's expected squared score with site $j$ absent or present, respectively, all other sites except the middle retained independently at rate $ta$. Let $U_{-j}$ be the fair score computed with that site deleted, on the same sampled inputs and with the same middle bit. When $j$ is present and its bit is revealed in addition to the observed sum and mask, the posterior mean becomes $U_{-j}$. Indeed subtracting the known term gives the smaller sum, and the revealed bit is independent of the other inputs. By the orthogonal projection identity for conditional expectations,

~~~math
      \mathbb E[(U-U_{-j})^2\mid j\text{ present}]=R_{-j}-R_{+j}.
~~~

The same equality holds conditionally on the positive middle sign by complementation. With site $j$ absent the difference is zero. In the planted experiment this proves

~~~math
 \mathbb E\mathop{\mathrm{Var}}(U_t\mid\omega_{\ne j})
              \le ta(R_{-j}-R_{+j}),
~~~

since the score on deleting $j$ is a predictor using only $\omega_{\ne j}$. On summing over $j$ the left side counts each squared coefficient once per nonconstant factor. On the right, $R'(t)=a\sum_j(R_{+j}-R_{-j})$ by differentiating the product mask probabilities. The posterior score given a fixed mask and sum has no dependence on the sampling rate. This proves (9).

The integral of $-tR'(t)$ is at most two since $R$ is nonincreasing and takes values in $[0,1]$. The integrated tail above degree $D$ is thus at most $2/(D+1)$. Combined with (8) this proves (2). The coupled pair of inputs in the definition of $K_\rho$ multiplies the contribution of each nonconstant factor by $\rho$, by independence and centering. Hence

~~~math
                   K_\rho=\int_0^2\sum_{k\ge1}\rho^k W_k(t)\,dt,
~~~

proving (3). The assertions about one covariance and every fixed degree follow by first taking the limit along the data and then letting $D$ grow.

## Passing to uniform masks

Write $F_s=\mathbb E F(I_s)$ for the fixed-size experiment. This is nondecreasing with increments at most $L$ by coupling. Consequently $h_N(t)$ differs from $F_{\lfloor tM\rfloor}$ by at most $L(1+\sqrt{tM})$ using the binomial variance. If $\Delta=o(1)$ then $F_{\lfloor M/L\rfloor}=M+o(M)$. Up to that size the increment bound forces $F_s=sL+o(M)$. Above it use monotonicity and $h_N(2)=M+o(M)$ to get $F_s=M+o(M)$ through $2M$. Conversely the typical estimate of assertion 2 implies $\Delta\to0$ by taking expectations at the single threshold size.

For concentration, exposing the first $s$ sites of the permutation gives a martingale with differences bounded by $L$. Indeed two choices of the next site can be coupled by a swap in the remaining order. The final masks then differ by at most one exchange and each entropy lies between the entropy of their intersection and that value plus $L$. The bounded differences inequality gives tails at most $2\exp(-u^2/(2sL^2))$ for $s>0$. A union bound over $s\le2M$ at fixed positive $u/M$ proves assertion 2.

This criterion concerns Shannon entropy and ordinary support. A lower bound on Shannon entropy need not be a lower bound on collision entropy. The [collision threshold theorem](the-binary-information-threshold-on-a-random-mask.md) gives all three quantities under an additional hypothesis on the largest conjugate rates. Here the missing estimate is decay of $K_\rho$ for one fixed $\rho>0$ in general. Even a sharp threshold at scale $M$ would still leave the need to bound $a$ away from zero.
