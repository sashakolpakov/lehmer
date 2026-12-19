# Mixed products of common sums in every finite quotient

At a minimum with a small relative loss, the signed readings common to many translates have small additive doubling. Multiplication behaves differently. A **single product** of two independent common sums has nearly maximal collision entropy in every quotient up to four thirds of the original log size. Adding more products moves the threshold up to twice that size. We give bounds on individual atoms, including after conditioning on the multipliers.

The two-factor bounds allow arbitrary finite quotients of the common polynomial ring. In particular they require no restriction on the characteristic, the residue degrees or the multiplicities. The sums must agree in the ring before reduction.

## Setting and main consequences

Use the [law for common signed sums](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#the-law). At width $n=2^j$ take any minimizing nontorsion algebraic unit for the ordinary binary log count $S=ns_j$. Let $P$ be the nontorsion part with multiplicities of its full gcd at threshold $\ln\sqrt2$. Write

~~~math
 R=\mathbb Z[T]/(P),\quad d=\deg P,\quad H=\ln M(P),\quad X=S-nH .
~~~

Work as $s_j\to0$ and $s_{j+1}/s_j\to1$. In particular $d=o(X)$, $X\to\infty$. Let $A$ be the ordinary binary sum set on the first $n$ powers of $T$ in $R$. For a finite nonempty set $D$ of translates put

~~~math
 C=\bigcap_{h\in D}T^h(A-A),\quad k=\max D-\min D,\quad
                          b=(S-kH)_+ .
~~~

We use sets with $b=O(X)$, including every pair of width-$`n`$ blocks with gap $g\ge0$, for which $b=(X-gH)_+$. More translates, even every intermediate one, are allowed. Call $b$ the parameter of the set. Different factors can use different sets of translates. Sampling means uniform in the set in $R$ with independent draws, before reduction.

Take any finite quotient $B=R/J$ with $L=\ln|B|=O(X)$. In expressions evaluated in $B$ we suppress the reduction map. All asymptotic errors below are uniform for fixed implied constants and fixed list lengths. For a random variable $Y$ in $B$, put

~~~math
       p_{\max}(Y)=\max_y\Pr(Y=y),\qquad
       p_2(Y)=\sum_y\Pr(Y=y)^2 .
~~~

**Theorem 1.** Take common sets of the same parameter $b$ and use independent samples $U_i,V_i$ from these sets. For $Z_r=\sum_{i=1}^r U_i V_i$ we have

~~~math
 \boxed{\begin{aligned}
   p_{\max}(Z_r)&\le \exp(-L+o(X))
             &&\left(r\ge2,\quad L\le\frac{2r}{r+1}b\right),
   \\ p_2(Z_r)&\le \exp(-L+o(X))
             &&\left(r\ge1,\quad L\le\frac{4r}{2r+1}b\right).
 \end{aligned}}                                                      \tag{1}
~~~

Thus for $L\le4b/3$ the reduced product set of **two sets** already has log size $L+o(X)$ by Cauchy–Schwarz. For the first line the expected largest atom conditional on all the $U_i$ also satisfies the indicated bound.

There is a different threshold when we include an ordinary summand. Take $V_0,V_1,\ldots,V_r$ of parameter $b$, and $U_i$ of parameters $a_i\le b$. Suppose

~~~math
      L=b+u,\qquad u\ge0,\qquad
                           \sum_{i=1}^r(a_i-u)_+\ge u.
~~~

Then for $Z=V_0+\sum_{i=1}^r U_iV_i$ we have

~~~math
 \boxed{\displaystyle
     \mathbb E_{U_1,\ldots,U_r}\,
       p_{\max}\big(Z\mid U_1,\ldots,U_r\big)
                                     \le \exp(-L+o(X)).}              \tag{2}
~~~

Here $p_{\max}$ of a conditional law uses that law's own most probable value. The same holds if $L\le b$ without the sum condition. With one multiplier of parameter $a\le b$ this reaches $L=b+a/2$. With $r$ multipliers of parameter $b$ it reaches $L=(2-1/(r+1))b$.

For example, for common sets $C,D'$ of parameters $b,a$ with $a\le b$, let $U$ be uniform on $D'$. For $L\le b+a/2$ and every $v\ge0$,

~~~math
              \Pr\big(\ln|C+U C|\le L-v\ \text{in }B\big)
                                     \le \exp(-v+o(X)).               \tag{3}
~~~

Indeed a conditional image of size at most $e^{L-v}$ has a largest atom at least $e^{-L+v}$. This quantifies an obstruction to small additive growth under multiplication, even if the multiplier is itself required to have all the signed representations of a second gap.

A direct consequence of (2) concerns returning to a common set after a product. Take $U,V_0,V_1$ of parameter $b$, a target common set $C'$ of parameter $b'$ and a quotient with $L=3b/2+o(X)$. For any shifts $y(U)\in B$ chosen after seeing $U$,

~~~math
              \Pr(V_0+UV_1\in y(U)+C'\text{ in }B)
                           \le \exp(b'-3b/2+o(X)).
~~~

For $L\le3b/2$ this follows by counting the target points. With arbitrary $L=3b/2+o(X)$ the same proof of (2) below adds only $o(X)$ in the exponent. Such quotients always exist by taking $R/2^aR$ with $a=\lfloor 3b/(2d\ln2)\rfloor$, since $d=o(X)$. Thus the same estimate holds before reduction. For $b'=b$ it bounds the proportion of returns to any translate by $\exp(-b/2+o(X))$.

## The two inputs about each set

For a common set of parameter $b$ and $V$ uniform on it, we have

~~~math
 \begin{aligned}
    \ln|C|&=b+o(X),\qquad \ln|C+C|\le b+o(X),
    \\ p_{\max}(V\bmod I)&\le \exp(-\min(t,b)+o(X)),
                  \qquad t=\ln |R/I| .
 \end{aligned}                                                       \tag{4}
~~~

The first size and the last assertion are [Theorem 1 for individual gaps](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#the-law). For doubling use [the bound (4) there](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#bounding-one-fiber) at threshold zero and ideal $R$. After subtracting a fixed element of $C+C$ the squared radius in the two-block metric is at most $32d$ instead of $8d$, changing only the $O(d)$ error. Thus every set in (4) has a ratio $|C+C|/|C|=\exp(o(X))$. All conclusions hold also for the common sets with disjoint representations in that theorem, and for any subsets of log size $b+o(X)$.

## Counting characters by the ideal they detect

For an additive character $\chi$ of $B$ let

~~~math
     I_\chi=\{x\in R:\chi(xy)=1\text{ for all }y\in R\},
                      \qquad t_\chi=\ln|R/I_\chi| .
~~~

This is an ideal containing $J$. On the additive group of $R/I_\chi$ the pairing $(x,y)\mapsto\chi(xy)$ is nondegenerate. We will use the bound

~~~math
       \#\{\chi:t_\chi=t\}\le
                       \exp\big(\min(L,2t)+o(X)\big).                 \tag{5}
~~~

Here is an elementary proof for all monic $P$. The number of ideals of index $m$ in $\mathbb Z[T]$ is at most $m$ times the number of chains of positive integers

~~~math
                  a_{i+1}\mid a_i,\qquad
                  \prod_{i\ge0}a_i=m,\qquad a_i=1\text{ eventually}.
~~~

Indeed in an ideal of finite index, let $a_i$ generate the subgroup of coefficients in position $i$ among members of degree at most $i$. Multiplication by $T$ gives the divisibilities. The sizes of the images of the successive degree spaces in the quotient grow by factors $a_i$ and stabilize at $m$. Choose a generator $f_i$ with leading coefficient $a_i$ in degree $i$, modulo the previous degree part of the ideal. For $i=0$ it is determined. Given the earlier choices, $(a_{i-1}/a_i) f_i$ agrees with $T f_{i-1}$ modulo that previous part. In the lower $i$ positions this allows at most $(a_{i-1}/a_i)^i$ choices, since the degree-below-$`i`$ quotient is generated by $i$ elements and its subgroup killed by an integer $c$ has size at most $c^i$. Multiplying the bounds gives exactly $m$. These choices determine the ideal by successive removal of leading terms.

The chain count is $\prod_{p^v\parallel m}p_{\rm part}(v)$, with $p_{\rm part}$ the ordinary partition number. It is $\exp(o(X))$ uniformly for $\ln m=O(X)$. Indeed $p_{\rm part}(v)\le 2^v$ and $\ln p_{\rm part}(v)=o(v)$ by evaluating the convergent partition product at each fixed real argument between zero and one. Bound the large primes by $2^v\le p^{\epsilon v}$ and then the finitely many smaller ones by $O_\epsilon(p^{\epsilon v})$. The same argument bounds the number of divisors of $|B|$ by $\exp(o(X))$. In particular this bounds the number of possible $t$. For a given $t=\ln m$, each ideal lifts to one in $\mathbb Z[T]$ and supports at most $m$ additive characters through its quotient. This proves (5).

## Conditional Fourier estimate

Allow arbitrary parameters $a_i,b_i$ for $U_i,V_i$, and put

~~~math
         f_i(t)=\big(\min(t,a_i,b_i,a_i+b_i-t)\big)_+ .
~~~

For $\mu_i$ the law of $V_i$ in $B$ write $\widehat\mu_i(\chi)=\mathbb E\chi(V_i)$ and $(u\chi)(z)=\chi(uz)$. We have

~~~math
         \mathbb E_{U_i}|\widehat\mu_i(U_i\chi)|^2
                       \le \exp(-f_i(t_\chi)+o(X)).                  \tag{6}
~~~

Indeed put $t=t_\chi$. The map taking $u$ to $u\chi$ identifies $R/I_\chi$ with its character group by nondegeneracy. By (4), each input residue has mass at most $\exp(-\min(t,a_i)+o(X))$. Parseval bounds the unweighted sum of squares over all such characters by $\exp(t-\min(t,b_i)+o(X))$ using (4) for the second variable. Multiplication and the trivial bound one prove (6).

For the conditional law of $Z_r$ given the multipliers, Parseval and independence therefore give

~~~math
   \mathbb E_U p_2(Z_r\mid U)
     \le \exp(-L+o(X))
           \sum_{\text{possible }t}
                \exp\left(\min(L,2t)-\sum_i f_i(t)\right).             \tag{7}
~~~

Here $U$ denotes the entire list. To pass from $p_2$ to the largest atom we use the small doubling in (4). For any homomorphism on a Cartesian product of the sampled sets, write $W$ for the product, $Y$ for its image and $F$ for a largest fiber inside $W$. The translates of $F$ by one representative per element of $Y$ are disjoint subsets of $W+W$. Hence for the pushforward of the uniform law,

~~~math
       p_{\max}\le\frac{|W+W|}{|W|\,|Y|}
                   \le \exp(o(X))\,p_2 .
~~~

This applies after fixing the multipliers, including when some are zero divisors. We may also include an additional undilated variable or use minus signs.

A sufficient condition for the exponent inside (7) to be nonpositive for every $t$ is

~~~math
                     \sum_i\min(L/2,f_i(L))\ge L.                    \tag{8}
~~~

In fact $f_i(t)\ge\min(t,f_i(L))$ on $[0,L]$. For $0\le t\le L/2$ each summand therefore dominates $\min(L/2,f_i(L))$ multiplied by $2t/L$, and above $L/2$ this multiplier can be one. The case $L=0$ is immediate. With all parameters $b$, condition (8) holds for $r\ge2$ and $L\le 2rb/(r+1)$, giving the first line of (1). For the second line subtract an independent copy of $Z_r$ and apply the first argument with $2r$ terms to bound the probability of zero. This also proves the mixed version of (1) whenever (8) holds for the respective lists.

## Including an undilated variable

For (2) it suffices to consider $b<L\le2b$, as (4) proves the assertion below this interval and the sum condition forbids $L>2b$. Parseval for $Z$ has an extra factor $|\widehat\mu_0(\chi)|^2$ in the sum, with $\mu_0$ the law of $V_0$. For a fixed $t$ the sum of this factor over the characters in (5) is at most

~~~math
                            \exp(\min(t,L-b)+o(X)).
~~~

Indeed the sum over all characters is at most $\exp(L-b+o(X))$ by (4). For each fixed ideal of log index $t$, sum over all characters factoring through that ideal to get at most $\exp(t-\min(t,b)+o(X))$, again by Parseval. If $t\le b$, multiply this by the bound $\exp(t+o(X))$ on the number of ideals from the proof of (5). For $t>b$ the global estimate suffices since $L-b\le b$.

Thus the factor $\min(L,2t)$ in (7) is replaced by $\min(t,L-b)$. The sum of the $f_i(t)$ is at least $\min(t,\sum_i f_i(L))$, and $f_i(L)=(a_i-u)_+$ in the present setting. This proves (2), hence (3).

## Products with any fixed number of different gaps

For this extension suppose that all residue fields of $B$ have log size $o(X)$. This includes arbitrary finite quotients of bounded residue characteristic, since every residue degree is at most $d=o(X)$. It also includes quotients of arbitrary size in which the residue degrees times the logs of the residue characteristics are $o(X)$. We now allow $L$ to be arbitrarily large.

Fix $k\ge1$ and take $k$ common sets $C_i$ of parameters $\delta X\le b_i\le M X$, for fixed $M,\delta>0$. Write $W=C_1\cdots C_k$ for the set of products. For each $\epsilon>0$ there exists a positive integer $r$ depending only on $k,M,\delta,\epsilon$ such that

~~~math
        \boxed{\ln|\underbrace{W+\cdots+W}_{r\text{ copies}}
                      \bmod J|
           \ \ge\ \min\left(L,\sum_{i=1}^k b_i\right)-\epsilon X-o(X).} \tag{9}
~~~

We prove a point probability estimate. Choose $0<\eta<\min(\delta/2,\epsilon/k)$. Starting with $Y_1$ uniform on $C_1$, recursively put

~~~math
        Y_i=\sum_{\ell=1}^{m}Y_{i-1,\ell}\,V_{i,\ell},\qquad
          h_i=\sum_{j=1}^{i} b_j-(i-1)\eta X .
~~~

At each step take independent copies of the preceding variable and independent uniform samples of $C_i$, all mutually independent. Use one integer $m\ge\max(2,kM/\eta)$ throughout. In every quotient $B'$ of $B$ of log size $t$, we claim

~~~math
                p_{\max}(Y_i\bmod B')
                        \le \exp(-\min(t,h_i)+o(X)).                  \tag{10}
~~~

For $i=1$ use (4), at any index. For the induction first use quotients with $t\le h_i$. Equation (6) only needs the maximal atom bounds on each multiplier in the character quotients. Hence it applies with parameters $h_{i-1},b_i$ by the induction hypothesis. The conditional passage from $p_2$ to $p_{\max}$ only needs small doubling for the factors left unfixed, which are copies of $C_i$. In (8), the summands now have value at least $\min(t/2,\eta X)$, since $h_{i-1}+b_i-t\ge\eta X$. The choice of $m$ proves (10) on this range.

For $t>h_i$ take a further quotient of log size between $h_i-o(X)$ and $h_i$. Indeed a composition series of the ring as a module over itself has ideals as its terms and simple factors isomorphic to residue fields. The step sizes on the log scale are therefore $o(X)$. A point probability cannot decrease under this further reduction, so the upper bound there proves (10) also in $B'$. This argument only invokes character counting on quotients of log order $O(X)$, uniformly even when $\ln |B|$ is much larger.

After distribution of products over sums, $Y_k$ is a sum of $r=m^{k-1}$ members of $W$, which proves (9). In particular a bounded number of such sums fills the log size up to a vanishing relative error at any fixed positive slack $L\le\sum_i b_i-\epsilon X$, when $L\gg X$. The same lower bound in (9) with the full sum of the parameters holds in $R$ itself by taking a sufficiently large quotient $R/2^a R$.

The two-factor estimates (1)–(3) have **no** residue field restriction. For instance if $P$ has a root $x$ in a prime field, they apply to reduction at $x$ for every prime in the stated size range, including a prime whose log size is comparable to $X$. In particular the common sums cannot remain confined to a set of log size $b+o(X)$ after one multiplication in a quotient with $b+\delta X\le L\le4b/3$ for fixed $\delta>0$. This rules out that form of multiplicative closure. The estimates do not bound the sum of the normalized gap lengths across the minimizing widths.
