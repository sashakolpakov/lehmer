# Short intervals in a cyclotomic cycle

Let $\zeta$ have exact order $r\ge2$ over $\mathbb C$. For a set $I$ of integer exponents, let $\lambda_r(I)$ be the infimum of $`\ln\det M/\mathop{\mathrm{rank}}M`$ over all nonzero integer lattices $M$ of relations on $(\zeta^i)_{i\in I}$. Here $\det M$ denotes Euclidean covolume in the span. Use infinity when there are no relations. A translate of $I$ gives the same number.

**Theorem.** Write $P(B)=\prod_{p\le B}p$ over primes, for an integer $B\ge2$.

1. If all prime divisors of $r$ exceed $B$, then $\lambda_r(I)\ge(\ln B)/8$ on **any** list of distinct residues modulo $r$.
2. For arbitrary $r$, put $a_0=\prod_{p\mid r,\ p\le B}p$. The same bound holds whenever the sites in $I$ are distinct modulo $r/a_0$. In particular

~~~math
    m P(B)\le r \quad\Longrightarrow\quad
         \boxed{\displaystyle \lambda_r([0,m))\ge(\ln B)/8.}          \tag{1}
~~~

Consequently the infimum for $m$ consecutive sites tends to infinity uniformly as $r/m\to\infty$. This holds even for orders divisible by every small prime. No conjectural lower bound on Mahler measure enters the argument.

## Orders without small prime factors

Use the [full-cycle formula (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle). The full-cycle infimum equals

~~~math
      \frac12\min_{\varnothing\ne A\subseteq\{p:p\mid r\}}
          \frac{S_A}{R_A-1},\qquad
      R_A=\prod_{p\in A}\frac p{p-1},\qquad
      S_A=\sum_{p\in A}\frac{\ln p}{p-1},
~~~

where $p$ runs over primes. Restricting to fewer sites can only increase the infimum, by zero padding.

Fix $A$, writing $R=R_A$ and $S=S_A$. Give each positive integer $j$ with all prime factors in $A$ weight $1/j$, including $j=1$. The total mass is $R$ and the sum of the weights times $\ln j$ is $RS$ by multiplication of geometric series. Let $R(x)$ be the mass through $x\ge1$. Multiply every such $j\le x$ by each integer $1\le c\le B$. All products are distinct by unique factorization. Thus with $H_N=\sum_{i=1}^N1/i$,

~~~math
                H_B R(x)\le H_{\lfloor Bx\rfloor}\le H_B+\ln x .
~~~

Integrating the tail gives

~~~math
       RS=\int_0^\infty (R-R(e^u))\,du
                    \ge \int_0^{H_B(R-1)}(R-1-u/H_B)\,du
                    =\tfrac12 H_B(R-1)^2 .
~~~

Also $RS\ge(\ln B)(R-1)$ since every $j>1$ with positive weight exceeds $B$. Use this last bound for $R\le2$ and the integral bound for $R\ge2$. As $H_B\ge\ln B$, both give $S/(R-1)\ge(\ln B)/4$, proving part 1.

## Removing the small prime factors

Write $r=ab$ where $a$ contains the full powers of the primes at most $B$ dividing $r$. Then $a$ and $b$ are coprime. Put $s=a/a_0$. Choose primitive roots $\xi,\eta$ of orders $a,b$ with $\zeta=\xi\eta$, by the Chinese remainder theorem. Order one is allowed, with root $1$.

Over $\mathbb Q(\eta)$ a basis of $\mathbb Q(\zeta)$ consists of

~~~math
             \xi^u\prod_{p\mid a_0}\xi_p^{j_p},
              \qquad 0\le u\lt s,\qquad 0\le j_p\lt p-1,                    \tag{2}
~~~

where $\xi_p$ has order $p$ and $\xi^s=\prod_{p\mid a_0}\xi_p$. To see this, write $i=u+sv$. Expand each $\xi_p^v$ by reducing $v$ modulo $p$ and replacing exponent $p-1$ by the negative sum of powers with exponents $0,\ldots,p-2$. Thus all powers $\xi^i$ are spanned, and (2) has size $s\varphi(a_0)=\varphi(a)=\varphi(r)/\varphi(b)$, the extension degree. This also proves two properties of the expansion of $\xi^i$.

* Every coefficient belongs to $`\{0,1,-1\}`$.
* Each nonzero coefficient has $u\equiv i\bmod s$.

For a basis coordinate $c$ let $D_c$ be the set of sites where its coefficient $\epsilon_{ci}$ is nonzero. Every integral relation $v$ on $I$ then satisfies

~~~math
                    \sum_{i\in D_c} \epsilon_{ci}v_i\eta^i=0 .         \tag{3}
~~~

The exponents on $D_c$ are distinct modulo $b$. Indeed equality modulo $b$ would combine with equality modulo $s$ to give equality modulo $sb=r/a_0$, excluded by hypothesis. If $b=1$, each $D_c$ has at most one site and there is no nonzero relation. Otherwise part 1 applies to (3).

## Keeping the determinant through all coordinates

Start with a nonzero relation lattice $M$. Project onto the sites of $D_c$ and change the indicated signs. The image is an integer lattice of relations as in (3). If its rank is $j$, its covolume is at least $B^{j/8}$, including the convention for rank zero. The kernel $K$ consists of the rows of $M$ vanishing on $D_c$, and

~~~math
                        \det M\ge \det K\, B^{j/8}.
~~~

Indeed complete an integer basis of $K$ to one of $M$ by lifting a basis of the image. After projection off the span of $K$ the additional vectors have volume $\det M/\det K$. Further projection onto the indicated sites cannot increase this volume.

Repeat on $K$ with the next basis coordinate. The supports $D_c$ may overlap. The kernel after all coordinates is zero because every $\xi^i$ is nonzero. The image ranks therefore sum to $`\mathop{\mathrm{rank}}M`$. Multiplication proves part 2, and $a_0\le P(B)$ gives (1).
