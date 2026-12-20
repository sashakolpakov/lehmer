# Higher collision moments on one random mask

Suppose uniform growth fails. Use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion), with multiplier $x$ in an $n$-bit prime field. Write $M$ for the log number of ordinary binary sums on the first $n$ powers and $h=M/n$. Here $M\to\infty$ and $h\to0$.

Choose a uniform $k$-subset $J$ of the positions. Let $C(J)$ be the probability that two independent words on $J$ have equal sums. All bits are independent with a common bias $t\in(0,1)$. Write $q=2t(1-t)$ and $a=1-q$. For integral $r$ the moment below asks that $r$ independent pairs all collide on **the same** set of positions.

## Real moments and a local consequence

For each fixed real $r\ge1$ put $A=a^r$, $D=1-A$, $b=rA/D$ and $Z_{r,k}=\mathbb E_J C(J)^r$. If $k/M\to\lambda>0$, set $u=\min(1,\max(0,(\lambda-b)/r))$. Then

~~~math
 \boxed{\begin{aligned}
   -\frac1M\ln Z_{r,k}
       &\longrightarrow G_r(\lambda)
          =\min_{0\le v\le1}\{rv-\lambda\ln(A+Dv)\}
       \\ &=\begin{cases}
          -\lambda\ln A&\lambda\le b,
          \\ \lambda-b-\lambda\ln(\lambda D/r)&b\le\lambda\le b+r,
          \\ r&\lambda\ge b+r,
         \end{cases}
   \\ \frac{Z_{r,k+1}}{Z_{r,k}}&\longrightarrow A+Du .
 \end{aligned}}                                                       \tag{1}
~~~

For **$`r>1`$** sample $J$ with probability proportional to $C(J)^r$. At each unused site form the exact ratio

~~~math
              B_i(J)=\frac{C(J\cup\{i\})}{C(J)}\in[a,1].
~~~

Under this law the following limits hold in probability, for every continuous $f$ on $[a,1]$.

~~~math
  \boxed{\begin{aligned}
   \frac1{n-k}\sum_{i\notin J} f(B_i(J))
                    &\longrightarrow (1-u)f(a)+u f(1),
   \\ \frac{-\ln C(J)}M&\longrightarrow
          y_r=u+\lambda\frac{A(1-u)}{A+Du}\ln(1/a).
  \end{aligned}}                                                      \tag{2}
~~~

Thus even in the middle interval where the average is intermediate, almost every insertion has nearly an endpoint effect. For fair bits it doubles the reciprocal collision probability or leaves it almost unchanged. The weighting matters. The [first moment](the-collision-rate-on-a-random-set-of-powers.md#a-count-with-exactly-k-positions) alone does not determine the typical collision probability for a uniform mask.

## A finite inequality on the Boolean cube

For independent retention with probability $p$ write $\mathbb E_p$. Let $F$ be any positive function of a subset of a finite set, with every insertion ratio between $a$ and one. For $r\ge1$,

~~~math
      (\mathbb E_p F^r)^{1/r}\le\mathbb E_{p'}F,\qquad
                  p'=\frac{1-(1-p+p a^r)^{1/r}}{1-a}.              \tag{3}
~~~

Indeed $(1-p+p z^r)^{1/r}$ is convex in $z$, so on $[a,1]$ it is bounded by its chord $1-p'+p'z$. Apply this on the last coordinate. The resulting function, the $p'$-average in that coordinate, has the same insertion bounds on the other coordinates by addition. Induct. For $0<r<1$ the function is concave, so the inequality reverses.

For uniform $\xi$ in the prime field of order $P$, write

~~~math
    c_i=\cos(2\pi\xi x^i/P),\quad X=\frac1n\sum_{i\lt n} c_i,\quad
    w_i=a+q c_i,\quad F_z(J)=\mathbb E_\xi e^{zMX}\prod_{i\in J}w_i .
~~~

Fourier inversion gives $F_0=C$. For $z\ge0$ the weight has nonnegative Fourier coefficients, so the mean of each cosine under the normalized weight is nonnegative. Also $0\le w_i\le1$. Thus (3) applies to every $F_z$.


## Bernoulli masks and coefficient bounds

Let $p/h\to s>0$. In (3), $p'q/h\to sD/r$. The [pressure law in the prime](the-critical-abel-average-vanishes-at-the-selected-primes.md#the-abel-average-and-the-spectrum) gives

~~~math
  \frac1M\ln\mathbb E_{p'} F_z
     =\frac1M\ln\mathbb E_\xi e^{zMX}\prod_{i\lt n}(1-p'q+p'q c_i)
       \longrightarrow -sD/r+(z+sD/r-1)_+.
~~~

Indeed replacing the product by $\exp(-np'q(1-X))$ costs $O(np^2)=o(M)$ in logarithms. At $z=0$ use also $C(J)\ge\max(a^{|J|},e^{-M})$ by the insertion bound and Cauchy–Schwarz on the full support. Hence

~~~math
       \boxed{\displaystyle
       -\frac1M\ln\mathbb E_p C^r\longrightarrow\min(sD,r).}          \tag{4}
~~~

The probability of size $k$ has log divided by $M$ tending to $-s+\lambda+\lambda\ln(s/\lambda)$ by Stirling's formula and $k=o(n)$. Keeping just this size in the upper bound from (3) gives, for $0\le z<1$,

~~~math
    \liminf -M^{-1}\ln\mathbb E_J F_z^r
              \ge \min(sD,r(1-z))-s+\lambda+\lambda\ln(s/\lambda).
~~~

Optimizing at $s=\lambda/A$ clipped from above to the corner $r(1-z)/D$ in the first branch, or $s=\lambda$ clipped from below to the corner in the second branch, yields

~~~math
    \liminf -M^{-1}\ln\mathbb E_J F_z^r
              \ge\min_{0\le v\le1}\{r(1-z)v-\lambda\ln(A+Dv)\}.       \tag{5}
~~~

This follows by substitution with the three ranges separated at $b(1-z)$ and $(b+r)(1-z)$.

For the opposite bound at zero, take the first $\lfloor vn\rfloor$ sites as an interval $I$ for fixed $0<v<1$. Its log number of sums is at most $vM+o(M)$ by the [lifting and embedding estimates](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction). Thus

~~~math
     C(J)^r\ge e^{-rvM-o(M)} A^{|J\setminus I|}.
~~~

The mean of the last factor has log $k\ln(A+Dv)+o(M)$ by [sampling without replacement](the-collision-rate-on-a-random-set-of-powers.md#sampling-without-replacement), since the site weights are either $A$ or one. This proves the matching upper bound for the rate upon taking the minimum, allowing the endpoints by continuity. The unique minimizer is $u$.

## An adjacent ratio from a variance

Denote by $`\mathbb E_*`$ the law on $k$-subsets weighted by $C(J)^r$ and by $\mu_J$ the frequency law weighted by $\prod_{i\in J}w_i$. Write $m_i=\mathbb E_{\mu_J} c_i$, so $B_i=a+q m_i$ off the mask. Let a bar denote the uniform average over the remaining sites. Put

~~~math
              U_J=\overline{B_i^r},\qquad
              R_k=Z_{r,k+1}/Z_{r,k}=\mathbb E_* U_J .
~~~

For two unused indices put $B_{ij}=\mathbb E_{\mu_J} w_iw_j$, including when they are equal. By convexity,

~~~math
        B_{ij}^r\ge(B_iB_j)^r
            +r(B_iB_j)^{r-1}(B_{ij}-B_iB_j).
~~~

Average over independent uniform unused indices. The second term averages to $r$ times the variance under $\mu_J$ of $\overline{B_i^{r-1}w_i}$. Restricting to distinct indices changes the left average by at most $1/(n-k)$. On averaging over the weighted masks we obtain

~~~math
     R_k R_{k+1}\ge \mathbb E_* U_J^2-1/(n-k).
~~~

Since $R_k\ge A$, the log ratios can decrease by at most $O(1/n)$ per step for $k=O(M)$. Compare $\ln R_k$ to the averages over the preceding and following $\lfloor\eta M\rfloor$ steps for $0<\eta<\lambda$. These bound it below and above respectively up to $O(M/n)$. The log moment limit and then $\eta\downarrow0$ give $\ln R_k\to-G_r'(\lambda)=\ln(A+Du)$, also at either breakpoint. The same inequality now gives $`\mathrm{Var}_*(U_J)=o(1)`$.


## Why the insertion ratios concentrate at the endpoints

The function $M^{-1}\ln\mathbb E_J F_z^r$ is convex in $z$ by Hölder's inequality. Its derivative at zero is $`r\mathbb E_* \mathbb E_{\mu_J}X`$. Bound the derivative by a positive secant using (5) and equality at zero. The minimizer there is unique, hence taking the width limit and then sending $z\downarrow0$ gives

~~~math
               \limsup \mathbb E_* \overline{m_i}\le u .
~~~

Here discarding the used sites costs $O(k/n)$. For $r>1$ we also have the pointwise bound

~~~math
              (a+qm)^r\le A+Dm,\qquad 0\le m\le1,
~~~

strict except at zero and one. By the ratio limit the expected mean gap tends to zero. Markov's inequality and compactness show that the fraction in each closed interior interval tends to zero in probability. Since $U_J$ tends in probability to $A+Du$, this proves the first limit in (2).

For the other limit differentiate the rate in (1) in $r$ using the unique minimizer. This gives $\partial_r G_r=y_r$. Under the weighted mask law the exponential moments of $\ln C$ at small arguments $\pm\delta$ are exactly $Z_{r\pm\delta,k}/Z_{r,k}$. The two exponential Markov bounds therefore give concentration at $y_r$, with exponentially small probability of each fixed deviation, since we can take $0<\delta<r-1$.

## How rare are masks with many collisions?

Return to the uniform law and write $S=-M^{-1}\ln C(J)$. For any $r>1$ the local exponential rate at $s=y_r$ is exactly

~~~math
    \lim_{\eta\downarrow0}\lim_{n\to\infty}
            -M^{-1}\ln\Pr\{|S-s|<\eta\}=G_r(\lambda)-rs .             \tag{6}
~~~

The inner limit here can be read as either a lower or an upper limit. Indeed on this event the change from weighted to uniform probabilities has factor $Z_{r,k}e^{rMS}$, and the weighted probability tends to one. By continuity this covers the whole range $0<s<y_1$ since $y_r\to0$ as $r\to\infty$. For fair bits and $1<\lambda<2$, the upper endpoint is $y_1=\lambda-1+(2-\lambda)\ln2$.

The estimate stops short of determining the typical value in that interval. Extending the first limit in (1) to positive $r$ arbitrarily close to zero would give $S\to\min(\lambda\ln(1/a),1)$ in probability, by Markov's inequality, the deterministic upper bound on $S$ and $G_r(\lambda)/r\to\min(\lambda\ln(1/a),1)$. The reversal in (3) prevents that inference from this argument alone.
