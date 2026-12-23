# Optimal coverage by reciprocals of two-term binary sums

For binary sums of powers with bounded doubling and a small log rate, the number of dilates required to cover the prime cycle attains the elementary counting lower bound. The multipliers can all be prescribed by **one interval of consecutive exponents**. Two binary counts determine the starting exponent to within a constant times the number of rows. This also gives a necessary and sufficient boundedness test for uniform exponential growth.

## A theorem in one prime cycle

Fix $K>0$. Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. In $`\mathbb F_p`$ use

~~~math
   A_l=\sum_{j=0}^{l-1}\{0,x^j\},\qquad
   A=A_n,\qquad S_l=\ln |A_l|,\qquad S=S_n,\qquad
   g(y)=\ln\frac{|A+yA|}{|A|}.
~~~

Assume

~~~math
                   S\le n/400,\qquad g(1)\le K .                     \tag{1}
~~~

For sufficiently large $n$ in terms of $K$ set

~~~math
  k_0=\left\lceil\frac{\ln p}{S}\right\rceil-1,\qquad
           h=\frac{S-S_{\lfloor n/2\rfloor}}{\lceil n/2\rceil}.
~~~

Then $h>0$ and $`k_0`$ is bounded in terms of $K$. For every integer $`k_0\le k\le\sqrt n`$, put

~~~math
                    U=\frac{\ln p-S}{k},\qquad
                    J=\left\lceil U/h\right\rceil .
~~~

**Theorem.** There exists $j$ with $`J\le j\le J+O_K(k)`$, $1\le j$ and $j+k\le n$, such that the following denominators are nonzero and

~~~math
 \boxed{\displaystyle
        y_i=(1+x^{j+i})^{-1}\quad (0\le i\lt k),\qquad
                     A+\sum_{i=0}^{k-1} y_i A=\mathbb F_p .}          \tag{2}
~~~

With $`k=k_0`$ this uses the **least possible number of rows even allowing arbitrary multipliers**, since $r$ dilates have at most $`|A|^r`$ sums. For the selected interval and every nonempty subset $I$ of its indices, writing $`r=|I|`$,

~~~math
     \boxed{\displaystyle
          \ln\left|A+\sum_{i\in I}y_i A\right|
                         =S+rU+O_K(\min\{r^2k,k^2\}).}                        \tag{3}
~~~

For consecutive indices the error in (3) is $`O_K(rk)`$. In particular each $`g(y_i)=U+O_K(k)`$. Thus for $k=o(\sqrt n)$ all these individual gains are asymptotic to $U$ and the maximum is asymptotically minimal. Indeed, for any cover $`A+\sum_{i=1}^k z_i A=\mathbb F_p`$ the [different-summand Plünnecke inequality, Theorem 1.2](https://arxiv.org/pdf/0810.1488#page=1) with base $A$ and summands $`A,z_1 A,\ldots,z_k A`$ gives

~~~math
                    \ln p\le S+g(1)+\sum_i g(z_i).
~~~

The nonempty subset of the base supplied there still gives the whole field after addition of the summands. Thus $`\max_i g(z_i)\ge U-K/k`$.

The least starting exponent for a cover of the form (2) is $`J+O_K(k)`$. The threshold on $n$ and all implicit constants here depend only on $K$. The [many-scale theorem](simultaneous-growth-from-small-dilates-of-one-binary-row.md) treats variable doubling under a different hypothesis.

## A finite list of lifts

Write $`B_l`$ for ordinary binary sums on a lifted unit $\theta$, $F=\mathbb Q(\theta)$, $L=\mathbb Z[\theta]\subset F$, $d=\deg\theta$ and $H=\ln M(\theta)$. We first show that (1) allows a **finite list** of nontorsion units, each with $`0<H\le1/400`$, such that at every sufficiently large input one reduces to $x$ with $`|B_l|=|A_l|`$ for every $l\le n$.

Use the [ordinary doubling lift](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md) with $\eta=1/2$. Its parameter $w\gg n/K$ gives the whole binary partition and $`d=O_K(1)`$. Cauchy–Davenport gives $g(1)>0$. A cyclotomic order would be at least $n$, impossible in bounded degree. As $`1/400<(\ln2)/150`$, the [small-count converse and volume estimate (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) give $`H<1/50`$ and then $nH\le S$. The coefficient bound $2^d e^H$ for the minimal polynomial gives finiteness.

We can now work at a fixed unit and take the maximum of finitely many constants. Use real embedding coordinates with one plane per complex pair and let $b$ be the number of conjugates of modulus one, counting both in a pair. At each embedding define the radii

~~~math
 r_\sigma(l)=
   \begin{cases}
      1&|\sigma\theta|<1,
      \\ l&|\sigma\theta|=1,
      \\ |\sigma\theta|^l&|\sigma\theta|>1 .
   \end{cases}
~~~

Their product, over all embeddings, is $e^{lH}l^b$. Let $`V_l`$ divide each coordinate by the indicated radius, and use the maximum of the real and complex moduli. There exist fixed constants $\rho,C>0$ such that all large $l$ admit $`c_l\in L`$ with

~~~math
             L\cap\{\|V_l z\|\le\rho\}
                \subseteq B_l-c_l,\qquad
                   B_l\subseteq\{\|V_l z\|\le C\}.                   \tag{4}
~~~

Indeed the first assertion follows from the [central box (3)](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-central-box-for-a-sum-of-binary-rows) when $b>0$ and the [hyperbolic central box (1)](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements) otherwise. In the latter choose a cardinality within bounded distance of $l/2$ for each class modulo $(\theta-1)L$, since this quotient is finite cyclic generated by one. In both cases the central box can be recentered at an order point with smaller fixed radius because $`V_l\theta^{\lfloor l/2\rfloor}`$ applied to a fixed fundamental cell of $L$ gives cells of vanishing diameter. The upper inclusion is geometric summation.

Counting cells in these boxes gives

~~~math
       S_l=lH+b\ln l+O_K(1)\quad(1\le l\le n),\qquad
       h=H+O_K(1/n),\qquad JH=U+O_K(1).                          \tag{5}
~~~

In particular $\ln p/S\to(\ln2)/H$ along the inputs from each unit. This limit is not an integer. Otherwise the algebraic unit $e^H$, the product of the outside conjugates up to sign, would have a positive power equal to two. Hence $`k_0=\lceil(\ln2)/H\rceil-1`$ eventually. Uniformly for all allowed $k$,

~~~math
     \frac Jn=\frac{(\ln2)/H-1}{k}+O_K\left(\frac{\ln n}{kn}+\frac1n\right).
~~~

In particular $`J\asymp_K n/k`$ and $`n-J\gg_K n`$. The last inequality uses the strict inequality $`k_0>(\ln2)/H-1`$ on a finite list.

## A consecutive interval of denominators

Put $`u_i=1+\theta^{j+i}`$. Take $j$ from the $bk+1$ consecutive candidates starting at $`J+C_0 k`$, with a fixed nonnegative integer $`C_0`$ to be chosen later. For sufficiently large $n$, we have $j+k\le n$ and $`n-j-k\gg_K n`$. We can ensure simultaneously that

~~~math
          \ln|\sigma u_i|=(j+i)\ln^+|\sigma\theta|+O_K(k)
                           \quad(0\le i\lt k) .                          \tag{6}
~~~

Indeed, for each neutral conjugate $z$ and fixed $i$, at most one candidate has $`|1+z^{j+i}|`$ below a third of the minimum of $`|1-z^l|`$ over $1\le l\le bk$. The minimum is at least $2^{1-d}e^{-bkH}$, by taking the nonzero integer norm of $1-\theta^l$ and bounding all the other factors. A union bound works. If $b=0$ no exclusions are needed. At all other embeddings (6) holds with bounded error by the triangle inequality. All $`u_i`$ reduce to nonzero elements, since $`\ln|N_{F/\mathbb Q} u_i|\le (j+i)H+d\ln2<\ln p`$.

Let $`\Lambda_I=L+\sum_{i\in I}u_i^{-1}L`$ and $`\Lambda=\Lambda_{\{0,\ldots,k-1\}}`$. We claim

~~~math
              \ln[\Lambda_I:L]=rjH+O_K(\min\{r^2k,k^2\}).             \tag{7}
~~~

The constants in (6) and (7) are independent of $`C_0`$. The upper bound follows by multiplying the individual indices $`|N_{F/\mathbb Q}u_i|`$. To get the first lower bound add the summands in order. Multiplication by the product $v$ of the preceding denominators takes all earlier summands into $L$. Hence the index gained in adding $`u_i^{-1}L`$ is at least the size of the image of $v$ on $`L/u_i L`$, namely

~~~math
                  \frac{|N_{F/\mathbb Q}u_i|}{[L:u_iL+vL]} .
~~~

For every earlier $a$, $`u_i-\theta^{i-a}u_a=1-\theta^{i-a}`$. Multiplying these equalities shows that $`u_i L+vL`$ contains $`\prod_{a\ \mathrm{earlier}}(1-\theta^{i-a})L`$. Its log index is therefore $`O_K(rk)`$, giving total loss $`O_K(r^2k)`$.

For the second lower bound put $w=1+\max I-\min I\le k$. In

~~~math
        1+X^{j+i}=\prod_{m\mid 2(j+i),\ m\nmid(j+i)}\Phi_m(X)
~~~

retain only cyclotomic factors with $m>2w$ and evaluate the retained product at $\theta$, obtaining $`v_i`$. The ideals $`v_i L`$ are pairwise comaximal. Indeed, modulo a common maximal ideal of residue characteristic $\ell$, the order of $\theta$ would equal the part prime to $\ell$ of an index $m$ from each of the two products. This follows from separability of $X^h-1$ for $\ell\nmid h$ and the identity

~~~math
         \Phi_{\ell^s h}(X)\equiv\Phi_h(X)^{\ell^{s-1}(\ell-1)}
                                             \pmod\ell\qquad(s\ge1)
~~~

obtained by dividing $`\Phi_h(X^{\ell^s})`$ by $`\Phi_h(X^{\ell^{s-1}})`$. One of the two indices would then divide the other. The smaller one would divide $`2|i-a|<2w`$ for distinct $i,a$, a contradiction.

Now $`\Lambda_I`$ contains the sum of the $`v_i^{-1}L`$, whose index over $L$ is the product of the absolute norms of the $`v_i`$ by the Chinese remainder theorem. The removed factors cost at most

~~~math
      \sum_{m\le2w}(1+2w/m)\varphi(m)(d\ln2+H)=O_K(w^2)
~~~

in log norm. Indeed $m\mid 2(j+i)$ occurs at most $1+2w/m$ times, and bounding each linear factor of $`\Phi_m`$ at every embedding gives the displayed cost. This proves (7), including an error $`O_K(rk)`$ for consecutive indices, since the individual log norms sum to $`rjH+O_K(rk)`$.

## From the lattice index to exact coverage

Reduction by $\theta\mapsto x$ is defined on $\Lambda$, since it extends to the ring obtained by inverting the $`u_i`$. It is onto. Its kernel $P$ is a lattice stable under multiplication by $\theta$ and has index $p$ in $\Lambda$. Therefore

~~~math
        \ln\mathop{\mathrm{covol}}(V_n P)
              =\ln p-S-kjH+O_K(k^2) .                             \tag{8}
~~~

By (5), the right side of (8) is at most $`-C_0 k^2 H+O_K(k^2)`$, with the error independent of $`C_0`$. Choosing $`C_0`$ sufficiently large on the finite list makes this covolume smaller than any prescribed positive constant.

Here this controls **every** class modulo $P$. By Minkowski's convex body theorem there is a nonzero $w\in P$ with $`\|V_n w\|\ll_d\mathop{\mathrm{covol}}(V_nP)^{1/d}`$. The $d$ vectors $w,\theta w,\ldots,\theta^{d-1}w$ are linearly independent over the rationals and form a real basis in embedding space. All lie in $P$ and their normalized norms are bounded by a fixed multiple of $`\|V_n w\|`$, since $`V_n`$ commutes with $\theta$. Rounding in this basis gives a representative $z\in\Lambda$ of each residue with

~~~math
                              \|V_n z\|\le\rho/2
~~~

by taking $`C_0`$ large enough in advance.

Write $`z=a+\sum_i b_i/u_i`$ with $`a,b_i\in L`$. For $l=\lfloor(n-j)/2\rfloor$, change each $`b_i/u_i`$ modulo $L$ to lie in a fixed bounded fundamental cell of $L$ multiplied by $\theta^l$, compensating in $a$. This keeps every numerator in $L$. Now

~~~math
          \|V_n(b_i/u_i)\|=O_K(1/n),\qquad \|V_n b_i\|=O_K(1/n).
~~~

Indeed $`l,n-j-k-l\gg_K n`$. On contracting coordinates the bounds are $`O_K(|\sigma\theta|^l)`$, on expanding ones at most $`O_K(|\sigma\theta|^{j+k+l-n})`$ and on neutral ones $`O_K(1/n)`$. Even the sum over $k\le\sqrt n$ is $o(1)$. Thus $a$ and all the $`b_i`$ are in the left side of (4) at $n$ for all sufficiently large inputs. The sums of these translated rows cover every residue. Removing the common total translation proves (2).

## Matching costs and the first starting point

At an arbitrary proposed interval starting at $j'\ge1$ with $j'+k\le n$ and nonzero reduced denominators, clear their product for any subset $I$. The resulting readings lift into $L$ with coordinate bounds

~~~math
      C(r+1)2^r r_\sigma(n)\max(1,|\sigma\theta|)^{r(j'+k)} .
~~~

Counting full lattice cells in this box enlarged by one fixed bounded cell gives

~~~math
        \ln\left|A+\sum_{i\in I}(1+x^{j'+i})^{-1}A\right|
                              \le S+rj'H+O_K(rk).                    \tag{9}
~~~

This uses only the reduction of the cleared sums. With the full set of indices it forces $`j'\ge J-O_K(k)`$ for a cover. With the selected $j$ it gives the upper side of (3).

For the reverse, put $`M_I=S+\ln[\Lambda_I:L]`$. The same adjustments by $\theta^l L$ show that every point of $`\Lambda_I`$ in $`\|V_n z\|\le\rho/2`$ is attained by the translated rows in $I$ and the base. There are $`\gg_K\exp(M_I)`$ such points, counting each $L$-coset with the shrinking cells of (4).

The lattice $`V_n(P\cap\Lambda_I)`$ has covolume $`\asymp_K p\exp(-M_I)`$. Each of its nonzero vectors has norm at least a fixed multiple of the $d$-th root of that covolume. Indeed, multiplying the vector by the first $d$ powers of $\theta$ gives a basis of a sublattice of full rank, of covolume at most a fixed constant times the $d$-th power of the norm. Packing in the fixed ball bounds every fiber by $`O_K(1+\exp(M_I)/p)`$. Thus the log size of the image is at least

~~~math
                         \min(M_I,\ln p)-O_K(1).
~~~

Now $j\ge J$, $`JH=U+O_K(1)`$ and $S+rU\le\ln p$. Substituting (7) proves (3) with both stated errors.

## Simultaneous control of every subfamily

If the $k$ exponents may be selected from $2k$ consecutive positions, we can ensure the error $`O_K(rk)`$ in (3) for **every** subset of size $r$, retaining exact coverage. In particular when $k=o(\sqrt n)$ the joint gain relative to $rU$ tends to one uniformly over all nonempty subsets.

Choose the starting exponent as in (6), using $2bk+1$ candidates and testing all $2k$ positions. By the removed-factor estimate in (7) the sum over all positions of the log norms of their cyclotomic factors with index at most $4k$ is $`O_K(k^2)`$. Keep the $k$ positions with the smallest such costs. Each costs $`O_K(k)`$ since at least $k$ costs were as large as the largest retained one. Above $4k$ the remaining factors are still pairwise comaximal across positions. Thus (7) holds with error $`O_K(rk)`$ for every subset. Equations (8) and (9), and the proof using the kernel lattice, now apply with exponents offset by less than $2k$ and with $`C_0`$ enlarged if needed.

## The obstruction in purely finite terms

For every $n,p,x$ as at the start let $R(p,x)$ be the least number of rows in a cover of the form (2), counting $A$ itself, with $1\le j$ and $j+k\le n$. Use infinity if there is no such cover. At fixed $K$ set

~~~math
  C_K(n)=\max\big(\{0\}\cup\{R(p,x):p\text{ has }n\text{ bits},
              \ \mathop{\mathrm{ord}}_p(x)\ge n,\ \text{(1) holds}\}\big).
~~~

Let $`H_*`$ be the infimum of log Mahler measures of nontorsion algebraic units. Then

~~~math
  \boxed{\displaystyle
  \sup_{K\in\mathbb N}\limsup_{n\to\infty} C_K(n)
    = \sup\left(\{0\}\cup
        \left\{\left\lceil\frac{\ln2}{H}\right\rceil:
          H=\ln M(\theta)<1/400,\ \theta\text{ a nontorsion unit}\right\}\right).
       }                                                            \tag{10}
~~~

The upper bound follows from the finite list and (5), using that $H=1/400$ is impossible by transcendence of $e^{1/400}$. Conversely fix any unit on the right. Infinitely many primes admit a root of its minimal polynomial, since otherwise evaluation at large multiples of the product of all such primes would give integers of absolute value greater than one coprime to them all. At each sufficiently large such prime use that root as $x$. The norm of every nonzero difference of binary or ternary words of length $n$ is at most $`\exp(nH+d\ln(2n))<p`$. This transfers the counts, and the same bound for $\theta^j-1$ gives order at least $n$. The box counts in (4) give $`S=nH+b\ln n+O_\theta(1)`$ and $`g(1)=O_\theta(1)`$ by using twice the upper box. Thus one fixed $K$ suffices for this unit, and the counting lower bound gives the claimed value along these primes.

In particular (10) is finite if and only if $`H_*>0`$, equivalently [uniform exponential growth of ordinary sums](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit). The quantifiers matter. We proved optimal covers for each fixed $K$ and **one common upper bound on the number of rows for all $K$ remains open**. Only the starting bit length would be allowed to depend on $K$ in such a bound.
