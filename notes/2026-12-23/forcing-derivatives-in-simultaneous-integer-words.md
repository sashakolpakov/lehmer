# Forcing derivatives in simultaneous integer words

Suppose an integer word vanishes at one unit and at many prime powers of that unit. Small coefficient cost forces additional orders of vanishing. Each new order at the original point strengthens the requirements at every prime stride. Those requirements feed back into the order at the original point.

At the critical discriminant this gives a strict gain over multiplying the Mahler measures of the required factors. In one range the lower bound on log cost rises from $(1+o(1))Z\ln Z$ to $(5/3-o(1))Z\ln Z$. This includes a positive fraction of extra coefficient positions beyond the degree of the product.

## A finite derivative inequality

Let $\alpha$ be a nontorsion algebraic unit with no quotient of distinct conjugates a root of unity. For $v\ge1$ write $`P_v`$ for the monic minimal polynomial of $\alpha^v$. These have the same degree $d$, and $`H_v=\ln M(P_v)=vH`$ with $`H=\ln M(P_1)`$. In particular they are pairwise coprime. Put

~~~math
       D_v=\ln d-\frac1d\ln|\mathrm{disc}(P_v)|,\qquad D=D_1 .
~~~

We have $`D_v\le D`$, since $\mathbb Z[\alpha^v]\subseteq\mathbb Z[\alpha]$ and the discriminant gains the square of the index.

Let $`F(T)=\sum_{i=0}^n f_i T^i`$ be a nonzero integer word, $`B=\sum_i |f_i|`$ and $N=n/d$. Use any finite set $V$ of distinct positive integer strides with $F(\alpha^v)=0$ for all $v\in V$. Write $`a_v`$ for the multiplicity of $`P_v`$ in $F$. Then $`a_v\ge1`$ and $`\sum_{v\in V}a_v\le N`$.

Join two strides $u,v$ if the larger divided by the smaller is a positive power of a prime $p$. Give this edge weight

~~~math
                w(u,v)=(1+\min(v_p(u),v_p(v)))\ln p ,
~~~

where $`v_p`$ is the ordinary prime valuation.

**Theorem.** At each $v\in V$,

~~~math
 \boxed{\displaystyle
       \sum_{\substack{u\in V\\u\sim v}}a_u w(u,v)
         \le \ln B+NvH+a_v\left(D_v+\ln\frac{eN}{a_v}\right).}       \tag{1}
~~~

For example take $`V=\{1\}\cup\mathcal P`$ with $\mathcal P$ a nonempty set of primes. Write $`a=a_1`$, $`b_p=a_p`$ and $C=D+\ln(eN)$. When $C>0$,

~~~math
     a\ge\frac{\sum_{p\in\mathcal P} b_p\ln p-\ln B-NH}{C},
     \qquad b_p\ge\frac{a\ln p-\ln B-NpH}{C}.                         \tag{2}
~~~

Starting from all ones, round the two lower bounds up and retain any increases. If the sum ever exceeds $N$, the word cannot exist. Otherwise the lower bounds stabilize after at most $\lfloor N\rfloor$ strict increases. If the final bounds are $`l_v`$, the span of **all** words of cost at most the chosen cap satisfying the vanishing conditions has dimension at most

~~~math
                       \left(n+1-d\sum_v l_v\right)_+ ,
~~~

since every such word is divisible by $`\prod_v P_v^{l_v}`$.

### Congruences of the powered polynomials

For every integer $w\ge1$, prime $p$ and integer $j\ge1$,

~~~math
                   P_{wp^j}\equiv P_{wp^{j-1}}\pmod{p^j}.             \tag{3}
~~~

Indeed the companion matrix of $`P_w`$ has the conjugates of $\alpha^w$ as eigenvalues. Its $`p^j`$th power has characteristic polynomial $`P_{wp^j}`$. The coefficients are signed traces of powers of its exterior powers. For an integral square matrix $A$,

~~~math
              \mathrm{tr}(A^{p^j})-\mathrm{tr}(A^{p^{j-1}})
                                    \equiv0\pmod{p^j}.
~~~

To see this expand each trace as the sum of weights of closed walks. Group the index strings by their least cyclic period $p^i$. A primitive orbit of that length with weight product $c$ contributes $p^i c^{p^{j-i}}$ at length $p^j$. When $i=j$ this is already divisible by $p^j$. When $`i<j`$, subtract the contribution at the preceding length and use $c^{p^k}\equiv c^{p^{k-1}}\bmod p^k$ for $k\ge1$, by Fermat and repeated powering. This proves (3).

For $u\sim v$ it follows that $`P_u-P_v`$ is divisible coefficientwise by $`p^{1+\min(v_p(u),v_p(v))}`$. Thus the nonzero value $`P_u(\alpha^v)`$ is divisible by that integer in the ring of integers.

### The first nonzero derivative

For $j\ge0$ set $`F^{[j]}(X)=\sum_{i\ge j}\binom ij f_i X^{i-j}`$. Factor $`F=\prod_{u\in V}P_u^{a_u}\cdot R`$ over the integers. At $\beta=\alpha^v$,

~~~math
        F^{[a_v]}(\beta)=P_v'(\beta)^{a_v} R(\beta)
                              \prod_{u\ne v}P_u(\beta)^{a_u}\ne0 .
~~~

The absolute norm of $`P_v'(\beta)`$ is $`|\mathrm{disc}(P_v)|`$. By (3), taking absolute norms to the rationals gives

~~~math
       a_v\ln|\mathrm{disc}(P_v)|+
              d\sum_{u\sim v}a_u w(u,v)
         \le\ln\big|N_{\mathbb Q(\beta)/\mathbb Q}
                                    (F^{[a_v]}(\beta))\big| .
~~~

The upper bound at each conjugate $z$ is $`B\binom{n}{a_v}\max(1,|z|)^{n-a_v}`$. Taking logs of their product, dividing by $d$ and using $`\binom{n}{a_v}\le(en/a_v)^{a_v}`$ proves (1).

### A Euclidean norm bound

In (1) one may replace $\ln B$ by

~~~math
     \ln\|F\|_2+E_v,\qquad
      E_v=\tfrac12\ln\left(2e^2\left[2+2N(D+\ln N+2vH)\right]\right),  \tag{1a}
~~~

where $`\|F\|_2`$ is the Euclidean coefficient norm. This avoids the full conversion factor $\sqrt{n+1}$ when $N$ and the log discriminant deficit are small compared with $d$.

To prove this, list the conjugates $`z_j`$ of $\alpha^v$ and put $`w_j=z_j/\max(1,|z_j|)^2`$. Use normalized Lebesgue measure on the unit circle and let $\mu$ be the average of the Poisson kernels at $`e^{-1/n}w_j`$. Write $`s_k=\sum_j w_j^k`$. The [diagonal energy estimate before (4)](../2026-12-22/early-angular-energy-of-the-powered-polynomials.md#keeping-the-individual-diagonal-errors) at $t=d/n$ gives

~~~math
    \frac1d\sum_{k\ge1}\frac{e^{-k/n}|s_k|^2}{k}
                \le D+\ln N+2vH+\frac1{2N}.
~~~

Therefore by Parseval and $k e^{-k/n}\le n$,

~~~math
         \int\mu^2=1+\frac2{d^2}\sum_{k\ge1}e^{-2k/n}|s_k|^2
                       \le 2+2N(D+\ln N+2vH).
~~~

For any nonzero real polynomial $G$ of degree at most $n$ let $G^\dagger(T)=T^n G(1/T)$ and put $R=e^{1/n}$. On the circle set

~~~math
               U(z)=|G(Rz)|^2+|G^\dagger(Rz)|^2 .
~~~

Apply the Poisson upper bound to the log modulus of $G(Rz)$ at $`w_j/R`$ when $`|z_j|\le1`$. For $`|z_j|>1`$ use $G^\dagger$ instead, since $`|G(z_j)|=|z_j|^n|G^\dagger(w_j)|`$ by real coefficients. Averaging and using the larger boundary majorant $\frac12\ln U$ in both cases gives

~~~math
     \frac1d\sum_j\ln|G(z_j)|
        \le NvH+\tfrac12\int\mu\ln U
        \le NvH+\tfrac12\ln\left(\int U\int\mu^2\right).
~~~

The last inequality applies Jensen under $\mu$ separately to $\ln(U/\mu)$ and $\ln\mu$. Parseval gives $`\int U\le 2e^2\|G\|_2^2`$. Use $`G=F^{[a_v]}`$ and $`\|G\|_2\le\binom{n}{a_v}\|F\|_2`$ to obtain (1a).

### Application at one finite prime

The mechanism works for the simultaneous readings in [the two-reading test](../2026-12-22/two-readings-of-one-integer-word.md) and for longer lists. More precisely, take a prime $s$ and a residue $x$ with $`P_1(x)=0\bmod s`$. For a fixed cost cap $B$ suppose

~~~math
                   \ln s>d\ln B+n H\max_{v\in V}v .
~~~

Then a word of degree at most $n$ and cost at most $B$ with $F(x^v)=0\bmod s$ for every $v\in V$ has all the required native zeros. Indeed a nonzero value $F(\alpha^v)$ has absolute norm at most $`B^d e^{nvH}<s`$, whereas the congruence would make it divisible by $s$ by evaluation on $\mathbb Z[\alpha]$. In particular an order $`l_v`$ forced by (2) also gives $F^{[j]}(x^v)=0\bmod s$ for every $`0\le j<l_v`$.

## A cost bound at the discriminant scale

Consider a sequence of units as above with $H\to0$. By the [discriminant bound (1)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md), $D\to\infty$. Set

~~~math
              Z=\frac D{\ln D},\qquad L=\ln Z,\qquad
              H Z^3\longrightarrow \tau<\infty .
~~~

The same bound gives $\tau\ge9/4$ and $D\sim ZL$. Fix $\lambda\ge1$, $\rho>\lambda/2$ and take

~~~math
          \mathcal P=\{p\text{ prime}:p\le\lambda Z^2 L\},\qquad
          V=\{1\}\cup\mathcal P,\qquad n=\lfloor\rho d Z^2\rfloor .
~~~

The required product has degree $(\lambda/2+o(1))d Z^2$. For comparison, its log Mahler measure is

~~~math
             H\left(1+\sum_{p\in\mathcal P}p\right)
                            \sim \frac{\tau\lambda^2}{4} ZL           \tag{4}
~~~

by the prime number theorem and partial summation.

**Theorem.** Suppose $F$ is a nonzero integer word of degree at most $n$ vanishing at all these readings. Put $c=\rho\tau$ and $k=\lfloor c/2\rfloor$. Then

~~~math
       \boxed{\displaystyle
           \liminf\frac{\ln B}{ZL}
             \ge 2\lambda-(k+1)+\frac{k(k+1)}c .}                     \tag{5}
~~~

The same conclusion holds with $`\|F\|_2`$ in place of $B$. This bound and the separate lower bound (4) by Jensen both hold. At the critical value $\tau=9/4$ take $\lambda=4/3$. The bounds from (5) are

~~~math
  \begin{array}{c|c}
    \text{range of }\rho & \text{lower bound on }\liminf\ln B/(ZL)
    \\ \hline
    2/3<\rho\le 8/9 & 5/3
    \\ 8/9\le\rho\le16/9 & 2/3+8/(9\rho)
    \\ 16/9\le\rho\le2 & -1/3+8/(3\rho).
  \end{array}
~~~

Here (4) gives one, so the gain is strict for every $`2/3<\rho<2`$. The degree allowed can approach three times the degree of the required product. More generally, for each $`9/4\le\tau<4`$ the choice $\lambda=1$ and $`1/2<\rho\le2/\tau`$ gives one in (5), strictly exceeding $\tau/4$ in (4).

### Proof by counting the forced multiplicities

We prove the stronger Euclidean version. In (1a) every $`E_v`$ is $O(\ln Z)$ uniformly over the selected strides. Pass to a subsequence along which $`\ln\|F\|_2/(ZL)`$ tends to a finite liminf $A$. The case of infinite liminf is immediate. We have $a=O(Z)$. Indeed the prime number theorem gives $\gg Z^2$ primes in the upper half of the stride interval, one of which must have $`b_p=O(1)`$ since $`\sum b_p\le N`$. Apply the second inequality of (2) there with $\ln B$ replaced by $`\ln\|F\|_2+E_p`$. Pass to a further subsequence with $a/Z\to\ell$.

Write $t=p/(Z^2L)$. On any fixed closed subinterval of $`0<t\le\lambda`$, we have $\ln p=(2+o(1))L$ uniformly. Also $C\sim ZL$ and $NpH/(ZL)=ct+o(1)$. Thus (2) implies

~~~math
             b_p\ge 2\ell-A-ct-o(1).
~~~

Besides the required one copy at each prime, this forces a further copy for each integer $j\ge1$ with $`j<2\ell-A-ct`$ by a fixed positive margin. For the original point, (2) gives

~~~math
      \ell\ge\limsup\frac1{Z^2L}\sum_{p\in\mathcal P} b_p\ln p ,
~~~

since $NH=O(1/Z)$ and $`\ln\|F\|_2+E_1=O(ZL)`$. Count the first copies by the prime number theorem. For the others, count on subintervals away from zero and the equality endpoints, and then let the omitted lengths decrease to zero. Only finitely many $j$ can contribute at fixed $\ell$. Hence

~~~math
    \ell\ge G(2\ell-A),\qquad
       G(y)=\lambda+\sum_{j\ge1}
            \min\left(\lambda,\frac{(y-j)_+}{c}\right).               \tag{6}
~~~

This uses all the forced copies on the right, irrespective of any extra factors of $F$.

Set $y=2\ell-A$. Then $A\ge 2G(y)-y$. The continuous piecewise linear function $2G(y)-y$ is minimized at $y=k+1$. Indeed away from the breakpoints its slope is $2J/c-1$ where $J$ counts positive integers in $(y-c\lambda,y)$. For $`y<k+1`$ there are at most $k$ such integers. For $y>k+1$ there are at least $k+1$, since $c\lambda\ge k+1$ by $\lambda\ge1$ and $c>9/8$. At $y=k+1$ none of the summands is truncated at $\lambda$. Evaluating there proves (5).

## Injectivity for a growing digit alphabet

Suppose the original degree bound is approached in the form $H(\ln d/\ln\ln d)^3\to9/4$. Then $D\sim\ln d$ by $D\le\ln d$ and the discriminant bound, and $\tau=9/4$. For $\lambda=4/3$ and any fixed $`2/3<\rho\le8/9`$, use words of length $n+1$ with digits in

~~~math
                \{0,\ldots,\lfloor d^{7/6-\epsilon}\rfloor\},
                         \qquad 0<\epsilon<7/6 .
~~~

All simultaneous readings at $V$ are distinct for sufficiently large inputs. A difference word would have Euclidean norm at most $\sqrt{n+1}d^{7/6-\epsilon}$ with $\ln n\sim\ln d\sim ZL$, contradicting (5). This works after reduction at every prime satisfying the finite size and root conditions above. The Euclidean form of (4) alone reaches exponent $1/2$ for the alphabet.
