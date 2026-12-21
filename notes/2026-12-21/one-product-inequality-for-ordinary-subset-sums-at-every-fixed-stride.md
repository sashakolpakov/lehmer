# One product inequality for ordinary subset sums at every fixed stride

For $`x\in\mathbb F_p^\times`$ put

~~~math
      A_m(x)=\left\{\sum_{i=0}^{m-1}\epsilon_i x^i:
                         \epsilon_i\in\{0,1\}\right\},
                   \qquad Y_m(x)=|A_m(x)|.
~~~

Uniform growth means that for some $c>0$, at all sufficiently large $n$-bit primes every multiplier of order at least $n$ satisfies $`Y_n(x)\ge e^{cn}`$.

## The remaining inequality

Is there one fixed integer $j\ge2$ such that for arbitrarily large $N$, at every $(j+1)N$-bit prime $p$ and every $x$ with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$,

~~~math
           \boxed{\displaystyle
                     Y_{(j+1)N}(x)\ \ge\ Y_N(x)\,Y_N(x^j) ?}          \tag{1}
~~~

Only subsets of the same geometric progression occur. With $`A=A_N(x)`$ and $`B=A_N(x^j)`$, the left side counts

~~~math
             A+x^N\big(B+xB+\cdots+x^{j-1}B\big).
~~~

The right side counts pairs in $A\times B$. No particular map on the pairs has to be injective.

**Theorem.** This question is equivalent to uniform growth. Both of the following relaxations may be made together. Allow a loss factor $e^{o(N)}$ on the right, dividing the product by that factor uniformly in $p,x$. Also discard a vanishing fraction of the primes. Even a positive answer with these relaxations suffices.

More precisely fix any $K\ge2$. Take $(K+1)N$-bit primes and allow the stride $`j\in\{2,\ldots,K\}`$ to be chosen **after** seeing $p,x$. Write

~~~math
                D_j(N,x)=\ln\frac{Y_N(x)\,Y_N(x^j)}{Y_{(j+1)N}(x)} .
~~~

* Under uniform growth, for every sufficiently large fixed $K$ and every sufficiently large $N$, $`D_K(N,x)\le-\delta_K N`$ for every eligible input, for some $`\delta_K>0`$.
* If uniform growth fails, for **each** fixed $K\ge2$ there are $`\delta_K,\eta_K>0`$ such that at **every sufficiently large $N$**, at least a fraction $`\eta_K`$ of the primes have a single eligible $x$ satisfying

~~~math
                       D_j(N,x)\ge\delta_K N\qquad(2\le j\le K).      \tag{2}
~~~

Thus even finding one stride that works at each input would suffice, provided the list of choices is bounded absolutely. In the first assertion, $`Y_N(x)Y_N(x^K)\le4^N`$ and the full count is at least $e^{c(K+1)N}$. The substance is the converse. We prove it by first obtaining a strict excess at one finite width and then repeating that width inside a prime field.

## An excess at one common width

Suppose growth fails. The [ordinary collision estimate (1)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) gives nontorsion algebraic units with arbitrarily small positive log Mahler measure. Indeed minus the log collision probability is at most the log support, and we can take a nontorsion irreducible factor of the unit polynomial in that estimate.

Fix a sufficiently small positive cutoff depending just on $K$, as specified below. Among nontorsion units below the cutoff take $\alpha$ of least degree $d$, and put $H=\ln M(\alpha)$. Every $\alpha^j$ for $j\ge1$ has degree $d$. Otherwise the norm of $\alpha$ to $\mathbb Q(\alpha^j)$ is a nontorsion unit of smaller degree and log measure at most $H$. Its $j$-th power is a positive power of $\alpha$, and the measure bound follows by grouping conjugates in the norm and using $`(\sum u_i)_+\le\sum (u_i)_+`$ on the log moduli. Consequently $\ln M(\alpha^j)=jH$.

Let $`S_j(m)=\ln Y_m(\alpha^j)`$ use ordinary binary sums in the number field, and put

~~~math
                      E_j(m)=S_j(m)-mjH .
~~~

These subscripts denote strides throughout this note. For $j\le K$ take $KH\le1/100$. We use the [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) and the elementary embedding upper bound

~~~math
    E_j(v)\ge E_j(l)-d\ln64\quad(v\ge l\ge1),\qquad
                E_j(v)\le d\ln(8v).                                  \tag{3}
~~~

For the upper bound, at each conjugate $\beta$ of $\alpha^j$ all readings have modulus at most $`v\max(1,|\beta|)^v`$. Packing into boxes of side $1/2$ separates them by the nonzero integer norm of each difference.

For any prescribed $C>0$, by taking the measure cutoff sufficiently small in terms of $K,C$ we can ensure

~~~math
                     E_j(v)\ge Cd\qquad(1\le j\le K,\ v\ge rd)        \tag{4}
~~~

for some integer $r$ depending only on $C$. Here is a direct proof. Use $r$ blocks of $d$ successive powers at $\alpha^j$. Each block is an integral basis of $\mathbb Z[\alpha^j]$ since multiplication by a unit of this order is unimodular. On the dual torus the absolute characteristic function of a block therefore has $r$-th moment $`(\int_0^1|\cos\pi t|^r\,dt)^d`$. Fourier inversion and Hölder bound the largest probability for the sum of the blocks by this same number. Choose $r$ so large that the integral is below $e^{-C-1}/64$ and require $rKH\le1$. Then $`S_j(rd)\ge d(C+1+\ln64)`$ by reciprocal peak probability. Apply (3) to obtain (4).

Take $C=2\ln(K+1)+\ln64+1$. There are arbitrarily large $m$ among the powers of $K+1$ for which

~~~math
              E_1((K+1)m)-E_1(m)\le 2d\ln(K+1).
~~~

Otherwise summation over successive powers contradicts the upper bound in (3). By the first inequality of (3), $`E_1((j+1)m)`$ is at most $`E_1((K+1)m)+d\ln64`$ for every $j\le K$. Combining with (4) gives

~~~math
           S_1(m)+S_j(m)-S_1((j+1)m)
               =E_1(m)+E_j(m)-E_1((j+1)m)\ \ge d
                            \qquad(2\le j\le K).                      \tag{5}
~~~

The three terms linear in the length cancel exactly. Only the ordinary support estimates (3) and block independence were needed for this step.

## Repetition at all large prime widths

Fix one such $m$ large enough that

~~~math
                 S_1((K+1)m)\le (K+1)m(\ln2)/8 ,
~~~

which is possible by (3). Let $P$ be the minimal polynomial of $\alpha$. At length $N$ put $n=(K+1)N$ and take either of the two largest primes $b\le N/m$. Both satisfy $b\sim N/m$ by the prime number theorem. For either choice let $\beta^b=\alpha$. For all sufficiently large $N$, $P(T^b)$ is irreducible by the [norm argument for repetition](recovering-the-collision-radius-at-the-full-prime-width.md#repeating-an-integer-table-before-reduction). Indeed if the degree over $\mathbb Q(\alpha)$ were $`e<b`$, the relative norm of $\beta$ would have $b$-th power $\alpha^e$. Bézout would then give a $b$-th root of $\alpha$ in the fixed field, impossible for arbitrarily large $b$ by finiteness of bounded-degree units of bounded measure. Such a root in the fixed field would have log measure at most $H/b$, and finitely many possible minimal polynomials follow by bounding their coefficients through the elementary symmetric functions.

For every fixed $1\le a\le K+1$ and $1\le j\le K$,

~~~math
                \ln Y_{aN}(\beta^j)=b S_j(am)+o(b).                  \tag{6}
~~~

Split the positions by residue modulo $b$. A class starting at $u$ contributes $\beta^{ju}$ times a binary sum of powers of $\alpha^j$. These prefactors are independent over $\mathbb Q(\alpha)$ since $b>K$ and the exponents $ju$ are distinct modulo $b$. Each class has length $am$ or $am+1$, and only $a(N-bm)=o(b)$ have the latter length. This proves (6). In particular the log of the full binary support at $\beta$ is at most $n(\ln2)/8+o(n)$.

By the [degree-one prime count](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction), for a positive proportion of the $n$-bit primes there is a root $y$ of $P$ with $`\sqrt p<\mathop{\mathrm{ord}}_p(y)\le(p-1)/2`$ since $`2H<1`$. Discard primes with both candidates $b$ dividing $p-1$. This excludes $`O_m(2^n/n^2+1)`$ integers. Choose a remaining $b$ coprime to $p-1$ and take the unique $x$ with $x^b=y$. Its order equals that of $y$.

The full binary partition at $\beta$ transfers exactly to $x$ outside another negligible set of primes. There are at most $`Y_n(\beta)^2`$ distinct differences, and each nonzero difference has log absolute norm at most $bd\ln n+nH$, since $P(T^b)$ has log measure $H$. Thus it excludes at most $`O_{P,m,K}(\ln n)`$ primes of $n$ bits. Even summing over both $b$ costs $o(2^n/n)$ primes. A collision over the integers automatically reduces to one at $x$ by the relation $P(x^b)=0$. All counts used here are restrictions of the full partition since the largest tested exponent is below $n$.

Now (5) and (6) give $`D_j(N,x)\ge bd-o(b)`$ simultaneously for $2\le j\le K$. This proves (2), for example with $`\delta_K=d/(2m)`$ in that assertion.

## Choosing the cut and the stride after seeing the progression

In fact the two short lengths need not agree. One may cut the original word **anywhere** and select every $j$-th power in the remaining part, provided both counts use a positive fraction of all the sites.

**Theorem.** Uniform growth is equivalent to the following assertion. There is an $\epsilon>0$ such that for arbitrarily large $n$, at every $n$-bit prime and every eligible $x$, some integers $u,v\ge\epsilon n$ and $j\ge2$ with $u+jv=n$ satisfy

~~~math
                   \boxed{\displaystyle
                     Y_n(x)\ \ge\ Y_u(x)Y_v(x^j).}                    \tag{7}
~~~

The cut, length and stride may all depend on the input. As before, one may divide the right side by $e^{o(n)}$ and discard a vanishing fraction of the primes.

Under growth choose a large fixed $j$ and take $v=\lfloor n/(j+1)\rfloor$, $u=n-jv$. Then $u+v=2n/(j+1)+O(j)$, so $2^{u+v}$ suffices as an upper bound for the product. One can take $\epsilon=1/(2(j+1))$.

Under failure fix $`0<\epsilon\le1/3`$ and an integer $K\ge 2/\epsilon$. Use (3)–(4) with $C=2\ln(K+1)+2\ln64+2$. Choose $m$ as before, so $`E_1((K+1)m)-E_1(m)\le2d\ln(K+1)`$, and large enough that $`S_1((K+1)m)\le Km(\ln2)/8`$. Repeat with either of the two largest primes $b\le n/(Km)$. Then $n/b=Km+o(1)$ and each residue class for a full word has length at most $(K+1)m$. As before the full support has log at most $n(\ln2)/8$, so the same prime exclusions transfer **all** cuts at once.

Write $`S_i^\beta(w)=\ln Y_w(\beta^i)`$ for the repeated polynomial. For each $w\in[\epsilon n,n]$ all the class lengths $`l_a(w)`$, $`0\le a<b`$, lie in $[m,(K+1)m]$. They sum to $w$. For $i\le K$ the exact residue class formula is

~~~math
              S_i^\beta(w)=wiH+\sum_{a=0}^{b-1}E_i(l_a(w)).
~~~

By (3) each ordinary excess in this interval is between $`E_1(m)-d\ln64`$ and $`E_1((K+1)m)+d\ln64`$. Thus their range is at most $d(2\ln(K+1)+2\ln64)$. Each stride excess is at least $Cd$ by (4). For every allowed choice $`j\le 1/\epsilon<K`$, and $u+jv=n$ cancels the linear terms. This gives

~~~math
                  S_1^\beta(u)+S_j^\beta(v)-S_1^\beta(n)\ge 2bd.
~~~

Hence for every large $n$ a positive fraction of the primes have one $x$ at which **every** allowed product exceeds the full count by a factor at least $`\exp(c_\epsilon n)`$ with $`c_\epsilon>0`$. This proves the assertion. The case $\epsilon>1/3$ has no allowed splits.

## A bounded Abel average with no weights on the positions

For each $K$ form the rational numbers

~~~math
         a_N=\mathbb E_p\max_x\min_{2\le j\le K}
               \frac{Y_N(x)Y_N(x^j)}
                    {Y_{(j+1)N}(x)+Y_N(x)Y_N(x^j)} ,
                 \qquad G_K(z)=\sum_{N\ge1}a_N z^N ,
~~~

with the same prime lengths and order interval, and empty maxima zero. Under growth $`a_N`$ decays exponentially for all sufficiently large $K$. Under failure (2) gives $`\liminf a_N\ge\eta_K`$ for every fixed $K$. Thus a single $`\liminf_{z\uparrow1}(1-z)G_K(z)=0`$ suffices. Equivalently the proportion of primes having an $x$ with every $`D_j>0`$ need only tend to zero along a subsequence at one $K$. The estimate at a fixed $K$ remains open.

The passage between a sparse sequence of radial tests and a sparse sequence of interval averages has an elementary Tauberian direction here. Put $`B_L=L^{-1}\sum_{N=1}^L a_N`$. For any $t>0$ and $r=e^{-t/L}$ we have

~~~math
       L(1-r)e^{-t}B_L\le (1-r)G_K(r)\le tB_L+e^{-t}.                \tag{8}
~~~

The lower estimate retains the first $L$ terms. The upper one uses $`0\le a_N\le1`$ on the tail. Given a radial subsequence tending to zero in the normalized test, take $L=\lfloor1/(-\ln r)\rfloor$, so $t=-L\ln r\to1$ and the lower estimate gives $`B_L\to0`$. Conversely if $`B_L\to0`$ along some subsequence, take $t$ growing to infinity slowly enough that $t=o(L)$ and $`t B_L\to0`$. The upper estimate gives the required radial subsequence.

In particular it suffices that the averages be small on a sequence of **initial** intervals, with neither a rate nor a density condition on their lengths. The transfer in (2) is what rules out the possibility that the averages miss a sparse collection of obstructions.
