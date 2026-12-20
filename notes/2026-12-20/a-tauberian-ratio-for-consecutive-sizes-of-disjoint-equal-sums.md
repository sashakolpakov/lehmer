# A Tauberian ratio for consecutive sizes of disjoint equal sums

## The statement in the prime cycle

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. Write

~~~math
   S=\ln\left|\left\{\sum_{i\in A} x^i:A\subseteq[0,n)\right\}\right|.
~~~

For $I\subseteq[0,n)$ of size $m$, sample two **disjoint** sets $A,B\subseteq I$ uniformly among ordered pairs with $|A|=|B|=h$. Let

~~~math
      D_h^I(y)=\Pr\left(\sum_{i\in A}x^i-\sum_{i\in B}x^i=y\right),
                \qquad D_h^I=D_h^I(0).
~~~

The normalizing denominator is $\binom m{2h}\binom{2h}h$.

**Theorem.** If there is no uniform exponential lower bound on the number of ordinary subset sums, there is a sequence with $S\to\infty$ and $S=o(n)$ on which the following conclusions hold simultaneously. Take **any** $I$ with $m=n-o(n)$ and **any** integers $h$ with $2h/S\to\lambda\in(0,\infty)$. Put $u=\min(\lambda,1)$. Then

~~~math
   \boxed{\displaystyle
      \frac{\ln D_h^I}{S}\to f(\lambda)=\lambda\ln u-u,\qquad
                   \frac{D_{h+1}^I}{D_h^I}\to u^2 .}                  \tag{1}
~~~

In particular the next-size ratio tends to $1/4$ at $h\sim S/4$ and to one already at $h\sim S/2$. The second conclusion needs control beyond a logarithmic asymptotic. We prove the stronger estimates

~~~math
 \begin{aligned}
   \max_{y\bmod p}\frac{D_h^I(y)}{D_h^I}&\to1,
   \\ \max_{y\bmod p}
      \frac{|D_{h+1}^I(y)-u^2D_h^I(y)|}{D_h^I}&\to0 .
 \end{aligned}                                                         \tag{2}
~~~

Thus the same consecutive-size estimate holds in absolute error measured against the zero count for every residue, even a residue depending on all the data.

## Upper bound from a single transform

Use the [sequence in the Fourier transition proof](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-lower-and-upper-sides-of-the-transition). On it there is a unit of degree $d\le\sqrt n$ reducing to $x$ with log measure $H\to0$, $S\sim nH$, $d\ln(3n)=o(S)$ and

~~~math
       \ln\mathbb E_a\exp\left(H\sum_{i\lt n}\cos(2\pi a x^i/p)\right)
                                                          =o(S).       \tag{3}
~~~

In particular $\ln n=o(S)$. The log size of the subset support on any prefix of length $l\le n$ is at most $lH+d\ln(3n)$ by [norm packing (8)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent).

Write $k=2h$, $b_k=2^{-k}\binom k{k/2}$, $q_k(y)=b_kD_h^I(y)$ and $q_k=q_k(0)$. Flip $k$ uniformly chosen coordinates of a fair binary word on $I$. Then $q_k(y)$ is the probability of unchanged cardinality and a change of sum equal to $y$. For arbitrary numbers $\eta_i\in[-1,1]$, choose the $k$ positions uniformly and give them independent signs of respective means $\eta_i$. Let $L_k(y)$ be the probability of a signed sum $y$. For any $t>0$,

~~~math
    \binom mk t^k L_k(y)
       \le \mathbb E_a \prod_{i\in I}
            |1+t(\cos\theta_i+\mathrm i\eta_i\sin\theta_i)|,
                \qquad \theta_i=2\pi a x^i/p .
~~~

Indeed before taking absolute values the mean with a factor $e^{-2\pi\mathrm i ay/p}$ is the sum of these nonnegative terms over all sizes. Each factor is at most $\exp(t\cos\theta_i+t^2/2)$ by squaring. The log mean of the exponential with exponent $t\sum_{i\in I}\cos\theta_i$ is at most $o(S)+m(t-H)_+$ by (3), nonnegative Fourier expansion for including missing sites and the pointwise bound on any additional exponent. Take $t=\max(1,\lambda)H$. Since $k=o(m)$ and $mt^2=o(S)$,

~~~math
    \ln\binom mk+k\ln t=k(1+\ln(mt/k))+o(S).
~~~

Consequently, uniformly in $y$ and the sign means,

~~~math
     \ln L_k(y)\le S\big((\lambda-1)_+
                 -\lambda(1+\ln(\max(1,\lambda)/\lambda))\big)+o(S)
                    =S f(\lambda)+o(S).
~~~

The choice $\eta_i=0$ gives $q_k\le L_k(0)$, proving the upper bound. The extreme choices $\eta_i=\pm1$ also bound how many equal-sum neighbors any specified binary word can have at that distance.

## Matching at each even distance

Take $J=I\cap[0,\lfloor un\rfloor)$, $l=|J|\sim un$. The chance of choosing all $k$ positions inside $J$ has logarithm

~~~math
           \ln\frac{\binom lk}{\binom mk}=k\ln u+o(S).
~~~

On those positions the binary support has log size at most $uS+o(S)$. Apply the [fixed distance estimate (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md) to the whole pool $J$. Conditional on choosing the flips there, the probability of equal cardinality and equal sum is at least

~~~math
              \frac{\exp(-uS-o(S))}{k+1}-(Ck/l)^{k/2}
                  \ge\exp(-uS-o(S))
~~~

for some absolute $C$, since $k/S\to\lambda>0$ and $k/l\to0$. Multiplication gives the matching lower bound. Also $\ln b_k=O(\ln k)=o(S)$, proving the logarithmic assertion of (1). The use of the shorter interval when $\lambda<1$ is essential to this proof.

The same lower exponent holds for all but an exponentially small fraction of starting words. More precisely, let $d_k(w)$ be the fraction of the $\binom mk$ neighbors of $w$ at distance $k$ with the same sum and cardinality. For each fixed $\epsilon>0$,

~~~math
    \Pr_w\big(d_k(w)<\exp((f(\lambda)-\epsilon)S)\big)
                                    \le\exp(-\epsilon S+o(S)).
~~~

To see this, let $B$ be the set in question, of density $\rho$. We may suppose $\rho\ge e^{-2\epsilon S}$. Fix a word outside $J$, and write $\rho'$ for the density of the resulting section of $B$ on $J$. Split the section by sum and cardinality. The sum of squared densities of these classes is at least $(\rho')^2 e^{-uS-o(S)}$ by the support bound and Cauchy–Schwarz. Applying the [negative eigenvalue bound](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md#the-negative-spectrum-at-sparse-even-distances) to their indicators as in the fixed distance proof, the probability on $J$ of two endpoints in the same class is at least this quantity minus $(Ck/l)^{k/2}$. Indeed the constant components give the squared densities, and the total squared norm of all other components is at most one. Average over the fixed exterior, use $\mathbb E(\rho')^2\ge\rho^2$, and multiply by the probability that the flips lie in $J$. Thus the joint probability of a match with both endpoints in $B$ is at least $\rho^2\exp(S f(\lambda)-o(S))$. By the definition of $B$ this probability is at most $\rho\exp((f(\lambda)-\epsilon)S)$, giving the claim.

## Removing the averaging at two consecutive sizes

Choose $a$ uniformly modulo $p$ and $\phi$ uniformly on $[0,2\pi)$, independently. Given them choose independent signs $\sigma_i$ on $I$ of means $\cos(2\pi a x^i/p+\phi)$. Set

~~~math
   U=\left|\frac1m\sum_{i\in I}\sigma_i\right|,\qquad
   K_j=\binom mj^{-1}[z^j]\prod_{i\in I}(1+z\sigma_i).
~~~

Fourier inversion gives the exact formula

~~~math
            q_k(y)=\mathbb E\left[e^{-2\pi\mathrm i ay/p} K_k\right].    \tag{4}
~~~

Indeed average the signs first, expand the cosines and integrate $\phi$ to impose the balance condition. The same identity applies to every even $k$. The distribution of the random signs in (4) is independent of $k$.

The same construction gives a useful bound on $U$. Conditional expectation of $\exp(H\sum\sigma_i)$ is

~~~math
       (\cosh H)^m\prod_{i\in I}
             (1+\tanh(H)\cos(2\pi a x^i/p+\phi)).
~~~

Averaging and discarding the balance condition only increases the result. The product estimate used in (3) applies since $\tanh H\le H$. Changing $\phi$ by $\pi$ reverses the signs in law. As $mH\sim S$ and $mH^2=o(S)$, we obtain

~~~math
              \mathbb E e^{mH U}\le\exp(o(S)).                         \tag{5}
~~~

Here are the needed Krawtchouk estimates. Reverse all signs if necessary so their mean is $U$, without changing any even $K_j$. Logarithmic differentiation of the product gives

~~~math
     K_0=1,\qquad K_1=U,\qquad
      (1-j/m)K_{j+1}=U K_j-(j/m) K_{j-1}.
~~~

Fix a small constant $\gamma>0$. Uniformly through $j=k+2=o(m)$, the following bounds hold for all sufficiently large $m$.

* If $U\le\gamma$, then $|K_j|\le(2\gamma)^j$. This follows by induction since $\gamma/(2\gamma)+(j/m)/(2\gamma)^2\le1-j/m$ eventually.
* If $U\ge\gamma$, then $K_j>0$ and $K_{j+1}/K_j=U+O_\gamma(j/m)$ through $j=k+1$. In fact a preceding ratio of at least $\gamma/2$ gives this error by the recurrence, keeping the next ratio above $\gamma/2$. Hence $K_k=U^k\exp(O_\gamma(k^2/m))$ and $K_{k+2}/K_k=U^2+o(1)$.

Choose $\gamma<u/2$ so small that $\lambda\ln(2\gamma)<f(\lambda)$. The contribution of $U\le\gamma$ to both absolute expectations is exponentially smaller than $q_k$. On $U\ge\gamma$, the bound (5) gives for every closed $F\subseteq[\gamma,1]$

~~~math
   \mathbb E\big[|K_k|\,{\bf1}_{U\in F}\big]\le
       \exp\left(S\sup_{v\in F}(\lambda\ln v-v)+o(S)\right).
~~~

The exponent has unique maximum $f(\lambda)$ at $u$, including when $\lambda=1$. By the matching lower bound for $q_k$, all but $o(q_k)$ of the absolute expectation is in any fixed neighborhood of $u$. Combining this with positivity away from zero and the ratio recursion yields

~~~math
        \mathbb E|K_k|\sim q_k,\qquad
        \mathbb E|K_{k+2}-u^2 K_k|=o(q_k).                             \tag{6}
~~~

Now (4), (6) and $b_{k+2}/b_k=(k+1)/(k+2)$ prove (2) and the local ratio in (1).

## Exact coefficients after further deletions

For every set $J\subseteq I$ with $|J|=o(n/S)$,

~~~math
                  \max_y|D_h^{I\setminus J}(y)-D_h^I(y)|=o(D_h^I).    \tag{7}
~~~

Use the same $a,\phi$ and signs throughout (4). Write $K_k^L$ when the polynomial is formed on the pool $L$. At a single deletion $i\in L$ we have

~~~math
  K_k^L=\left(1-\frac{k}{|L|}\right)K_k^{L\setminus\{i\}}
               +\frac{k}{|L|}\sigma_i K_{k-1}^{L\setminus\{i\}}.
~~~

On $U\ge\gamma$, all intermediate absolute sign means are at least $\gamma/2$, so the ratio of the odd term to the even term on the right before weighting is bounded in absolute value by $4/\gamma$. Each deletion thus changes the even kernel by a factor $1+O_\gamma(k/n)$. The total factor is $1+o(1)$. On $U<\gamma$ the final absolute sign mean is at most $2\gamma$, so the final kernel has size at most $(4\gamma)^k$. Choose $\gamma$ smaller at the outset so that $\lambda\ln(4\gamma)<f(\lambda)$. Integration gives (7).

Now fix $r\ge1$. Choose disjoint $r$-sets $A_0,B_0$ uniformly in $I$ and let $Y$ denote their difference of sums. Then

~~~math
        \mathbb E\frac{D_h^I(Y)}{D_h^I}\longrightarrow u^{2r}.         \tag{8}
~~~

Indeed remove $A_0\cup B_0$ in the numerator using (7). The resulting average numerator is exactly $D_{h+r}^I$ by sampling the other two sets on the remaining sites, reversing the first pair, and forgetting the partition of the enlarged pair. Apply (1) successively. When $\lambda\ge1$, (2) and (8) force

~~~math
        \mathbb E\left|\frac{D_h^I(Y)}{D_h^I}-1\right|\longrightarrow0.
~~~

For example, almost every ordered pair $i\ne j$ of retained positions then gives as many representations of $x^i-x^j$ as of zero up to relative error $o(1)$, even forbidding those two positions in the representations. This compares two disjoint subsets of the same exact size in both counts.

## A finite inequality to target

For the full list write $D_h=D_h^{[0,n)}$. A sufficient and necessary condition for uniform exponential growth is the existence of some $\delta>0$ such that for every sufficiently large eligible input and $1\le h\le\delta n$,

~~~math
                D_h\ge 8^{-h}\quad\Longrightarrow\quad
                                    2 D_{h+1}\le D_h .                 \tag{9}
~~~

We can take $\delta<1/4$. If growth fails, choose the nearest integer to $S/2$. On the sequence of the theorem, $D_h^{1/h}\to e^{-2}>1/8$ and $D_{h+1}/D_h\to1$, violating (9). Conversely under uniform growth the [dissociated set bound](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-upper-estimate-under-uniform-growth) gives a log moment at most $C n t^2$ at the full width. In the upper coefficient bound use $t=\sqrt{k/n}$ with fair signs and $\binom nk\ge(n/k)^k$ to get $b_kD_h\le(e^{2C+1}k/n)^{k/2}$. Since $b_{2h}\ge 2^{-h}$, a small enough $\delta$ makes $D_h<8^{-h}$ throughout the interval.

The open implication (9) only compares two consecutive sizes and involves no exponential weight on the summands. A [single first crossing](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#a-test-using-two-consecutive-integers) gives a further restriction on which sizes need to be compared.
