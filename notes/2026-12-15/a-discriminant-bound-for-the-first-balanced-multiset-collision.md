# A discriminant bound for the first balanced multiset collision

Let $P$ be a monic irreducible integer polynomial of degree $d$, and let $\alpha$ be a root. A balanced collision of arity $j$ on $L$ sites is a pair of different multisets of $j$ indices from $0,\ldots,L-1$ with the same sum of powers of $\alpha$. Repetitions are allowed. Write $H=\log M(P)$ and $`D=|\mathop{\mathrm{disc}}P|^{1/d}`$, the root discriminant of the power order. All logarithms are natural.

Fix $h>0$ and put $F_h=-\log(1-e^{-h})$. For inputs with $H\le h$ and $d\to\infty$, a balanced collision occurs by arity

~~~math
                    j\le (1+o(1))\frac{d\log d}{2F_h}.
~~~

The first $L=(1/(e^h-1)+o(1))j$ sites suffice for this bound. If $d/D\to\infty$, one can replace $\log d$ by $\log(d/D)$. If $D\ge c d$ for a fixed $c>0$, a collision occurs with both arity and width $O_{h,c}(d)$. In each estimate the same formal collision holds at every reduction of $\alpha$ to a prime field. These estimates supplement the [finite-prime rank and collision bound](a-short-balanced-collision-from-the-large-digit-count-at-one-prime.md).

## An exact test at a specified arity and width

For $L\ge d$ let $A$ be the $d\times L$ matrix whose columns give $1,\alpha,\ldots,\alpha^{L-1}$ in the integral power basis. Let $\Delta_k(P)$ be the Gram determinant of the coefficient vectors of $P,TP,\ldots,T^{k-1}P$, with $\Delta_0=1$. Set $\gamma=j(L+j)/(L(L+1))$. If the $j$-multisets on these sites have distinct sums, then

~~~math
 \binom{L+j-1}{j}
    \le [2\pi e(\gamma+1/12)]^{d/2}\sqrt{\Delta_{L-d}(P)}
    \le [2\pi e(\gamma+1/12)L/D]^{d/2}e^{(L-1)H}.                 \tag{1}
~~~

Choose a vector $C$ uniformly among weak compositions of $j$ into $L$ parts. Its covariance matrix is $\gamma(I-\mathbf1\mathbf1^{\mathsf T}/L)$. For instance, differentiating $\prod_{i=1}^L(1-tz_i)^{-1}$ in the marked variables and extracting the coefficient of $t^j$ gives $\mathbb E C_i=j/L$, $\mathbb E[C_i(C_i-1)]=2j(j-1)/(L(L+1))$, and $\mathbb E[C_i C_k]=j(j-1)/(L(L+1))$ for $i\ne k$. Thus the endpoint $X=AC$ satisfies $`\mathop{\mathrm{Cov}}(X)\preceq\gamma AA^{\mathsf T}`$.

Add an independent uniform vector $U$ from $[-1/2,1/2]^d$. Distinct integer endpoints give translates of this cube with disjoint interiors. Under the distinct-sums hypothesis the differential entropy of $X+U$ equals $\log\binom{L+j-1}{j}$. Its covariance is at most $(\gamma+1/12)AA^{\mathsf T}$ since the first $d$ columns of $A$ are the identity. A Gaussian maximizes differential entropy at fixed covariance, giving the first bound with $\det(AA^{\mathsf T})$ in place of $\Delta_{L-d}(P)$.

These two determinants agree. Let $B$ have the $L-d$ shifted coefficient vectors of $P$ as rows. Then $AB^{\mathsf T}=0$, and the minor of $B$ on its last $L-d$ columns is triangular of determinant one. Complementary maximal minors of matrices with orthogonal complementary row spaces are proportional up to sign, by taking the exterior product of a basis of each space. Here the constant has absolute value one because the first $d$ columns of $A$ give the identity and the complementary minor of $B$ is unimodular. Summing squares of the minors yields the equality by Cauchy–Binet.

Let $V$ have rows $(1,\beta,\ldots,\beta^{d-1})$ indexed by the conjugates $\beta$ of $\alpha$. The rows of $VA$ are their first $L$ powers. Since $|\det V|^2=D^d$, Hadamard's inequality gives

~~~math
 D^d\det(AA^{\mathsf T})\le
    \prod_{P(\beta)=0}\sum_{i=0}^{L-1}|\beta|^{2i}
    \le L^d e^{2(L-1)H}.
~~~

This proves (1). In particular setting $2\pi e<18$ gives a sufficient test for a collision by integer or rational arithmetic in the first inequality after squaring.

## Optimizing the width

Take any fixed $a>0$ and $L=\lfloor aj\rfloor\ge d$. Stirling's formula gives

~~~math
 \log\binom{L+j-1}{j}=j[(a+1)\log(a+1)-a\log a]+O_a(\log(j+1)).
~~~

After subtracting the height cost in (1), the coefficient guaranteed on the left is $f_h(a)=(a+1)\log(a+1)-a\log a-ah$. It is maximized at $a=1/(e^h-1)$ since $f_h'(a)=\log(1+1/a)-h$. Its maximum is $\log(a+1)=F_h$. Also $\gamma\to(a+1)/a^2$. Consequently, distinct sums for this choice of width require

~~~math
                  F_h j\le \tfrac d2\log(j/D)+O_h(d+\log(j+1)).       \tag{2}
~~~

For every fixed $\eta>0$ take $j=\lceil(1+\eta)d\log d/(2F_h)\rceil$. Since $D\ge1$, the right side of (2) is at most $(d/2)(\log d+\log\log d+O_h(1))+O_h(\log j)$ for $0<\eta\le1$. This contradicts (2) for all sufficiently large $d$. Taking arbitrary $\eta>0$ proves the uniform first bound. Likewise, if $R=d/D\to\infty$, take $j=\lceil(1+\eta)d\log R/(2F_h)\rceil$ and use $\log(j/D)=\log R+\log\log R+O_h(1)$. For $D\ge cd$, take $j=\lceil Kd\rceil$, with $K$ a sufficiently large constant depending on $h,c$. The left side divided by $d$ grows linearly in $K$ whereas the right side divided by $d$ is at most $\tfrac12\log((K+1)/c)+O_h(1)+o(1)$. This gives the claimed linear arity and width. The computed maximum optimizes the width in (1) after the displayed uniform Hadamard bound.

For ordinary subsets of exactly $j$ indices, (1) holds with $\binom Lj$ on the left and $\gamma=j(L-j)/(L(L-1))$ for $L\ge2$. Indeed a uniform $j$-subset includes each site with probability $j/L$ and each pair with probability $j(j-1)/(L(L-1))$, giving the same covariance matrix with this value of $\gamma$. For $0<h<\log 2$, the three arity estimates therefore hold for distinct ordinary subsets upon replacing $F_h$ by $-\log(e^h-1)$. In this case the function to maximize over $a>1$ is $a\log a-(a-1)\log(a-1)-ah$. Its maximizer is $a=1/(1-e^{-h})$, and the stated value is $\log(a-1)$.

## A small integer example

For $P=T^2-T-1$ take $L=7$ and $j=4$. The two rows of $A$ are $(1,0,1,1,2,3,5)$ and $(0,1,1,2,3,5,8)$. Their Gram determinant is $41\cdot104-64^2=168$, and $\gamma=11/14$. The first inequality of (1) would give

~~~math
                 210^2\le [18(73/84)]^2\,168 < 210^2.
~~~

Thus the test forces a four-term collision. For example, $1+\alpha^3=2\alpha^2$, so adding two copies of $1$ on each side exhibits one. In the numerical prime band the degree of the lifted polynomial can grow. A fixed arity valid across that band remains open.
