# Adjacent fractional moments by deleting a site

For fractional powers the first-order convexity argument for two insertions reverses. We recover the ratio of adjacent moments by comparing the entropy of an ordered mask with the entropy of one site given all the others. Two bounds are useful, one for inserting a random site and one for deleting it. Both come from the reversed one-coordinate inequality at a **single bit bias**.

## Statement

Use a list of $n$ elements in a finite cyclic group and $M\to\infty$ with $h=M/n\to0$. For $J$ a subset of the positions write $C(J)$ for the probability of equality of two independent binary sums on $J$ with independent bits of the same fixed bias $t\in(0,1)$. Set $a=t^2+(1-t)^2$, $q=1-a$. For uniform sampling of $k$ sites let

~~~math
           Z_{r,k}=\mathbb E_k C(J)^r,\qquad
           A=a^r,\quad D=1-A,\quad L_v=A+Dv .
~~~

Fix $0<r\le1$. Assume that for every sequence $k/M\to\lambda\in(0,\infty)$,

~~~math
       -M^{-1}\ln Z_{r,k}\longrightarrow
              G_r(\lambda)=\min_{0\le v\le1}\{rv-\lambda\ln L_v\},    \tag{1}
~~~

and that the corresponding limits hold at orders in a neighborhood of $r$, with their own $A,D$. These hypotheses hold in the [three settings of the fractional moment theorem](fractional-collision-moments-from-a-short-description-of-site-weights.md#statement). They also follow from (1) for every positive order at the chosen bias.

Put

~~~math
       u=\min(1,\max(0,\lambda/r-A/D)),\qquad
       L=L_u,\qquad y=u/L,\qquad
       \kappa=-\ln L+(1-y)\ln A .
~~~

For $J$ sampled with probability proportional to $C(J)^r$ at size $k$, write $`\mathbb E_k^*`$ for expectation and $`B_i=C(J\cup\{i\})/C(J)`$ for an unused site. Use a bar for the uniform average over unused sites.

**Theorem.** Under the stated hypotheses, for every continuous function $f$ on $[a,1]$,

~~~math
 \boxed{\begin{aligned}
       Z_{r,k+1}/Z_{r,k}&\longrightarrow L,
       \\ \overline{f(B_i)}&\longrightarrow(1-u)f(a)+u f(1),
       \\ -M^{-1}\ln C(J)&\longrightarrow u+\lambda(1-y)\ln(1/a).
 \end{aligned}}                                                       \tag{2}
~~~

The two random limits hold in probability and mean. This includes the fair bias and order one. Together with the [higher-order result](higher-collision-moments-on-one-random-mask.md#real-moments-and-a-local-consequence) it gives all positive real orders in the indicated settings.

## Two one-sided estimates using the same moments

Write $c_i$ for the real part of the character at position $i$ for a uniform random character. Fourier inversion gives $C(J)=\mathbb E\prod_{i\in J}(a+qc_i)$. The product is nonnegative pointwise and has nonnegative Fourier coefficients, so $a\le B_i\le1$. In particular $a^k\le C(J)\le1$.

For a positive set function $F$ whose insertion ratios lie between $1$ and a fixed $b>0$, $b\ne1$, use the [reversed one-coordinate inequality](higher-collision-moments-on-one-random-mask.md#a-finite-inequality-on-the-boolean-cube)

~~~math
     \mathbb E_p F^r\ge(\mathbb E_{p'}F)^r,\qquad
     p'=\frac{(1-p+p b^r)^{1/r}-1}{b-1}.
                                                                         \tag{3}
~~~

The subscripts here denote independent retention probabilities. The map $x\mapsto(1-p+p x^r)^{1/r}$ is concave on $x>0$, so it dominates its chord on the interval with endpoints $1,b$ in either order. Apply this in one coordinate at a time. Averaging a coordinate preserves the insertion bounds on the others.

We will use two binomial mixtures of (1). If $T$ is formed by adding each unused site with probability $p=sh$ for fixed $s>0$, then

~~~math
 \lim M^{-1}\ln\mathbb E_{k,T} C(J\cup T)^r
       =\max_{0\le v\le1}
               \{-rv+\lambda\ln L_v+s(L_v-1)\}.                       \tag{4}
~~~

If instead $T$ is formed by deleting each used site with fixed probability $p\in(0,1)$, then

~~~math
 \lim M^{-1}\ln\mathbb E_{k,T} C(J\setminus T)^r
       =\max_{0\le v\le1}
               \{-rv+\lambda\ln((1-p)L_v+p)\}.                        \tag{5}
~~~

Indeed conditional on the resulting size $l$ the subset is uniform. Uniformly on each bounded range of $l/M$ we have

~~~math
      Z_{r,l}=\exp(o(M))\max_v e^{-Mrv}L_v^l
~~~

by (1), compactness and $a^{rl}\le Z_{r,l}\le1$ at $l/M\to0$. In the binomial sum a maximum can pass outside at cost at most the number of sizes, $O(M)$ on this range, by bounding each summand by the full sum at its own maximizing $v$. For (4) truncate at a sufficiently large fixed multiple of $M$. The discarded probability is at most $\exp(-CM)$ for arbitrarily large fixed $C$ by the exponential Markov bound, whereas the retained contribution has at least exponential size by taking no additions. This also permits restoring the tails in the maximized binomial sum. Its generating factors are $L_v^k(1-sh+shL_v)^{n-k}$ for (4) and $((1-p)L_v+p)^k$ for (5). This proves both formulas.

### Insertion

Apply (3) on the unused positions with $F(T)=C(J\cup T)$, $b=a$ and $p=sh$. Then $qp'=sDh/r+O_s(h^2)$. With $\mu_J$ the character law proportional to the product defining $C(J)$, Jensen's inequality gives

~~~math
 \begin{aligned}
       \ln\frac{\mathbb E_{p'}F}{C(J)}
         &=\ln\mathbb E_{\mu_J}\prod_{i\notin J}(1-p'q(1-c_i))
         \\ &\ge -p'(n-k)(1-\overline{B_i})-O_s(nh^2).
 \end{aligned}
~~~

After averaging over $J$, dividing by $Z_{r,k}$ and using Jensen again, the normalized log of the left side of (4) relative to $Z_{r,k}$ is at least

~~~math
              -\frac{sD}{q}(1-\mathbb E_k^*\overline{B_i})-o(1).
~~~

The right side of (4) has right derivative $L-1$ at $s=0$ because the maximizer there is uniquely $u$. This follows also by evaluating the difference quotient at the old and new maximizers. First take the input limit, then send $s$ down to zero. We obtain

~~~math
                       \limsup\mathbb E_k^*\overline{B_i}
                                      \le a+qu .                     \tag{6}
~~~

### Deletion

Given a tilted mask of size $k$, delete a uniformly chosen member $i$ and write

~~~math
         X=C(J\setminus\{i\})/C(J)\in[1,1/a] .
~~~

Write $\mathbb E_{\rm del}$ for expectation over the tilted mask and this choice. Apply (3) on $J$ with $F(T)=C(J\setminus T)$ and $b=1/a$, so

~~~math
                  p'=\frac{Da}{rAq}p+O(p^2).
~~~

The average $\mathbb E_{p'} F$ is a collision calculation with the signed difference at each site independently replaced by zero with probability $p'$. In the original independent digit law the probabilities of zero and of each sign were $a,q/2$. The new probabilities are $a+qp'$ and $(1-p')q/2$. Conditional on a return in the original digit law at this fixed $J$, the probability of a zero at $i$ is exactly $`a C(J\setminus\{i\})/C(J)`$. Comparing the two digit laws on the return and applying Jensen to their likelihood ratio gives

~~~math
 \begin{aligned}
 \frac1k\ln\frac{\mathbb E_{p'}F}{C(J)}
  &\ge a\bar X\ln(1+qp'/a)+(1-a\bar X)\ln(1-p')
  \\ &=p'(\bar X-1)+O(p^2),
 \end{aligned}
~~~

where $\bar X$ averages the deletion ratio over $i\in J$. Averaging as before shows that the normalized log in (5) relative to $Z_{r,k}$ is at least $r(k/M)p'(\mathbb E_{\rm del}X-1)-O(p^2)$. The right derivative of (5) at zero is $\lambda(1/L-1)$. Therefore

~~~math
             \limsup\mathbb E_{\rm del} X
                  \le 1+\frac{Aq}{Da}(1/L-1)
                   =y+(1-y)/a .                                      \tag{7}
~~~

This argument also works with a mask of size $k+1$, which has the same limiting $\lambda$. Neither (6) nor (7) used the neighboring orders.

## The entropy of one position

The unique minimizer gives $\partial_rG_r(\lambda)=u+\lambda(1-y)\ln(1/a)$. The last limit of (2) follows by taking the two exponential Markov bounds at orders $r\pm\delta$ as in the [higher-order proof](higher-collision-moments-on-one-random-mask.md#why-the-insertion-ratios-concentrate-at-the-endpoints). Boundedness gives convergence in mean. This is the only use of nearby orders.

Order a tilted $(k+1)$-subset uniformly. Its relative entropy against $k+1$ independent uniform positions, divided by $k+1$, tends to

~~~math
          \frac{G_r(\lambda)-r\partial_rG_r(\lambda)}{\lambda}
                   =\kappa.                                         \tag{8}
~~~

Indeed the log cost of distinctness is $O(k^2/n)=o(k)$, and on distinct lists the tilted density relative to uniform sampling without replacement is $C(J)^r/Z_{r,k+1}$. By the chain rule the mean conditional relative entropy of one slot given **all** the other slots is at least (8) up to $o(1)$. Conditioning on more slots can only increase the averaged relative entropy to the fixed uniform law, and exchangeability makes all the full conditional terms equal.

For the next formulas let $\mathbb E$ denote the tilted size $k$ law followed by an independent uniform unused site. Write $B=B_i$, $W=B^r$, $U=\overline{B_i^r}$ and $R=\mathbb E U=Z_{r,k+1}/Z_{r,k}$. The other $k$ sites in the ordered experiment have density $U/R$ relative to the tilted size $k$ law. Given them, the last slot has density $W/U$ relative to uniform on the unused sites. Thus the full conditional relative entropy is

~~~math
        \ln\frac n{n-k}
           +\frac1R\left(\mathbb E W\ln W-\mathbb E U\ln U\right).
~~~

In particular deletion from size $k+1$ gives the law of $X=1/B$ under density $W/R$ relative to $\mathbb E$.

For $0<U\le1$, the tangent bound for $U\ln U$ at $L$ has an additional quadratic term $(U-L)^2/2$ since its second derivative is at least one. Use this in the full conditional entropy bound to obtain

~~~math
 \boxed{\displaystyle
        \tfrac12\mathbb E(U-L)^2\le\mathbb E\phi(B)+o(1),\qquad
        \phi(b)=b^r(r\ln b-\ln L-1-\kappa)+L.}                       \tag{9}
~~~

## Two chords

The function $\phi$ is strictly convex on $[a,1]$. Indeed

~~~math
      \phi''(b)=r b^{r-2}
          \left[r+(r-1)(r\ln b-(1-y)\ln A)\right]>0 ,
~~~

since $r\ln b-(1-y)\ln A\le r\ln 2$ and $0<r\le1$. Its counterpart on deletion,

~~~math
      \psi(x)=x^r\phi(1/x)=-r\ln x-\ln L-1-\kappa+Lx^r ,
~~~

is strictly convex on $[1,1/a]$ because

~~~math
      \psi''(x)=r x^{-2}(1-(1-r)Lx^r)>0
~~~

by $(1-r)2^r<1$. The two endpoint differences are

~~~math
     \phi(1)-\phi(a)=-D-\frac{A}{L}\ln A,\qquad
     \psi(1/a)-\psi(1)=\ln A+\frac{LD}{A}.
~~~

They have opposite signs unless both vanish. Also

~~~math
      (1-u)\phi(a)+u\phi(1)=0,\qquad
                y\psi(1)+(1-y)\psi(1/a)=0.                           \tag{10}
~~~

If $\phi(1)\ge\phi(a)$, take the chord of $\phi$ between the two endpoints. Its slope is nonnegative, so (6) and (10) give expected chord value at most $o(1)$. Hence (9) gives $U\to L$ in mean square and the expected gap between $\phi$ and its chord tends to zero.

Otherwise the chord of $\psi$ has positive slope. Use (7) at size $k+1$ and (10) under the deletion law. Since $`\mathbb E\phi(B)=R\,\mathbb E_{\rm del}\psi(X)`$ and $A\le R\le1$, (9) again gives mean square convergence and vanishing expected chord gap under that law. Its density $W/R$ is at least $A$, so concentration away from the interior transfers back to $\mathbb E$.

In either case $\Pr(a+\epsilon\le B\le1-\epsilon)\to0$ for every fixed $\epsilon>0$, by strict convexity. The expected fraction of interior sites therefore tends to zero, and Markov's inequality gives the same in probability. Since $U\to L=A+Du$, the limiting fraction near one is $u$. Equivalently approximate $f(b)$ by the affine function of $b^r$ agreeing with $f$ at $a$ and one. The averaged error tends to zero in mean. This completes (2), including the breakpoints.
