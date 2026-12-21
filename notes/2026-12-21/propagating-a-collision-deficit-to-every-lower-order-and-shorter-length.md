# Propagating a collision deficit to every lower order and shorter length

## The inequality in one cyclic group

Let $p$ be a prime, $`x\in\mathbb F_p^\times`$ and $N\ge1$. For independent fair binary polynomials $f,g$ of length $m$ starting at degree zero, put

~~~math
     B_j(m)=-\ln\Pr\{(T-x)^j\mid f-g\bmod p\},\qquad
     u=B_1(N),\quad t=u/N,\quad D=\frac{2u-B_1(2N)}{u}.
~~~

Take $`B_j(0)=B_0(m)=0`$. The number $D$ belongs to $[0,1]$ by independence on disjoint blocks and monotonicity of collision cost in length. The same notation can use divisibility by $P^j$ over the integers for any monic integer unit polynomial $P$ with a nontorsion root.

**Theorem.** There are absolute $`c,c_0,C>0`$ with the following property. Take $k\ge2$ with $`kt\le c_0`$. At a prime assume the bit length and the order of $x$ are at least $kN$. Then simultaneously for all $0\le j\le k$ and $0\le m\le M\le kN$,

~~~math
 \boxed{\displaystyle
     B_k(M)-B_j(m)\le (kM-jm)t+
                   C k^2u\big(\sqrt D+e^{-c/t}\big).}                \tag{1}
~~~

Equivalently the deficit $`jm t-B_j(m)`$ can decrease by at most the error in (1) on increasing both the order and the length within this range. There is no requirement that either length divide the other, or that $j$ divide $k$. The coefficient of the larger deficit in this comparison is **one**.

For instance, given fixed $R>0$, suppose $k\to\infty$, $k\le R/\sqrt t$, and

~~~math
          B_k(kN)\ge(k^2-2^{-k})u,\qquad
                     B_1(2N)\ge(2-2^{-4k})u.                          \tag{2}
~~~

Every entry of the rectangle then satisfies

~~~math
      -o(2^{-k})\le\frac{jm t-B_j(m)}{u}
                      \le(1+o(1))2^{-k}\qquad(0\le m\le kN,\ j\le k).
                                                                         \tag{3}
~~~

The right inequality follows from (1) and the left from (5) below for every positive $j$. At order zero the difference vanishes. In particular **every** positive order $`j<k`$ passes (2) with $j$ in place of $k$, including $j=k-1$. The same holds throughout $`kt\le c_1`$ for a sufficiently small absolute $`c_1>0`$, since $k^2 e^{-c/t}=o(2^{-k})$ uniformly in this range.

The additional measurement at $2N$ is important. The [one-count propagation theorem (4)](an-abel-sum-at-one-multiplier-and-a-tauberian-bound-on-missing-orders.md#a-finite-test-in-one-prime-cycle) controls a fixed fraction of the lower orders with reduced precision at the exponential endpoint. We use (2) below to obtain an exact cutoff at that endpoint.

## Controlling the ordinary excess from doubling the length

Write $`f_F(s)`$ for the log volume of $s$ consecutive coefficient shifts of $F$, $`H_F=\ln M(F)`$ for log Mahler measure, $`d_F=\deg F`$, and

~~~math
       E_F(s)=f_F(s)-sH_F,\qquad F_F(m)=f_F(m-d_F)\quad(m\ge d_F).
~~~

Here $M(F)$ denotes Mahler measure, independent of the length $M$. Take the polynomial $B$ supplied by the [ordinary estimate (1)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives), with $B$ vanishing in the ordinary reading. Write $`b=d_B`$, $`H=H_B`$, $`X=E_B(N-b)`$, $L=\ln(1/t)$. For sufficiently small $t$ the estimate gives

~~~math
        H\ll t,\quad bL\ll X,\qquad
        u=NH+X+o(X)+O(u e^{-c_2/t})
~~~

for some absolute $`c_2>0`$, with the little-oh uniform as $t\to0$. In particular $X\ll u$ and $\ln((N-b)/b)\gg L$. By the [comparison of different widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
      E_B(2N-b)\le X+O(X/L+b)=X+o(X),\qquad E_B(kN)\ll X .
~~~

For the second estimate use $`k\le c_0/t`$. The same bounds hold at smaller shift counts by monotonicity. The [collision upper bound for a relation lattice](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group) gives $`B_1(2N)\le 2NH+X+o(X)`$. Subtracting from $2u$ now gives

~~~math
        \delta=D+e^{-c_2/t},\qquad
        X+b+|u-NH|\ll\delta u.                                      \tag{4}
~~~

For any $1\le i\le k$ and $m\le kN$,

~~~math
          B_i(m)\le im t+O(k^2\delta u),\qquad
          F_{B^i}(m)\le im t+O(k^2\delta u)\quad(m\ge ib).             \tag{5}
~~~

For the volume take $l=\lceil(m-ib)/i\rceil$ and use the [power bound (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) at $il$ shifts. It gives $`f_{B^i}(il)\le i^2(f_B(l)+b/2)`$, with the zero case immediate. Rounding costs at most $i^2 H=O(i^2 b)$. The collision bound costs at most $ib\ln2$ more. At $`m<ib`$ identical pairs suffice.

By splitting the length at $m$ and using (5) it now suffices to prove the equal-width assertion

~~~math
       B_k(M)-B_j(M)\le(k-j)M t+O(k^2 u\sqrt\delta).                  \tag{6}
~~~

The case $j=0$ follows immediately. We can assume $\delta$ is below a sufficiently small absolute constant, since otherwise (5) and $M\le kN$ suffice. We may also assume $`M\ge C_3 k^2 u\sqrt\delta`$ for a large absolute $`C_3`$, since $`B_k(M)\le M\ln2`$.

## A high threshold at the lower order

Fix $`1\le j<k`$ and put $\lambda=\delta^{-1/2}$. In width $w$ let $`\Lambda_j(w)`$ be the integer lattice of relations for the order-$`j`$ reading, and minimize

~~~math
    C_j(w)=\min_{U\subseteq\Lambda_j(w)}
                 \big(\ln\det U+\lambda(w-\mathrm{rank}\, U)\big),
                   \qquad \det 0=1 .
~~~

At $M$ use the fitting shifts of $B^j$ as a trial. They fit because $kb\ll k\delta u\ll M$. By (4)–(5),

~~~math
          C_j(M)\le j M t+O(k^2 u\sqrt\delta)
                  \le kMt+O(M/C_3),\qquad C_j(M)\ll k^2u.            \tag{7}
~~~

Choose $`c_0`$ small and $`C_3`$ large so that $`C_j(M)\le M/10`$.

We need a monic unit polynomial $A$ vanishing in the order-$`j`$ reading, of degree $a$, with

~~~math
        F_A(M)+\lambda a\le C_j(M)+O(k^2u\sqrt\delta),
                        \qquad a\ll k^2u\sqrt\delta .                \tag{8}
~~~

Here the constants are independent of the possibly unbounded $\lambda$.

Use [the recurrence at the full width](the-entire-collision-sequence-at-the-full-width.md#a-recurrence-from-the-full-width). To check uniformity, the costs are nondecreasing by intersection with a coordinate hyperplane. The greatest rank minimizers are nested under both paddings, primitive in the relations and saturated in the ambient integer lattice. Indeed in the prime case the saturation index is a power of $p$ bounded by $`e^{C_j(M)}<p`$. In the integer case the quotient by the relations has no torsion. Their codimensions are at most $`C_j(M)/\lambda\ll k^2 u\sqrt\delta`$ by integrality. From $\lceil M/2\rceil$ on, each minimizer is nonzero and its span and shift increase rank at least once, so the codimensions do not increase.

At the last $`w<M`$ where the codimensions in $w,w+1$ agree, let their value be $d$. Such a tie exists since $`d\le C_j(M)/\lambda\le M/10`$ for every codimension in this range. Then $M-w\le d+1$, and $d\ge1$ by saturation and nontriviality of the reading. The consecutive-shifts argument in the cited proof gives $w-d$ shifts of one primitive polynomial. Removing any leading power of $T$ preserves the relation and gives a polynomial of degree $a\le d$ with both ends nonzero. Its log measure is at most $`C_j(M)/(w-d)<\ln2`$ by Jensen, so it can be made monic with unit constant. It cannot be constant. Extending these shifts to $M-a$ costs $O(d)$ because at most $2d+1$ are added and log volume increments are nonincreasing with average $O(1)$ so far. This proves (8), keeping $\lambda a$ on the left.

## Completing the order with the ordinary polynomial

Let $r=k-j$ and $S=AB^r$, a relation at order $k$, with degree $h=a+rb$. We claim

~~~math
               F_S(M)\le F_A(M)+rMt+O(k^2u\sqrt\delta).              \tag{9}
~~~

For the [circle density formula (2)](a-saving-for-products-of-two-different-recurrences.md#comparing-the-two-optimizing-densities) at cap $M$, use the notation $`\mu_F`$ for the folded root measure, $`\nu_F`$ for its optimizing density, $`h_F\ge0`$ for the potential correction of mean $`\bar h_F`$ and $`\mathcal L_F`$ for the optimized value. Put $`[v,w]=\int(V*v)w`$, $`V(x)=-\ln|2\sin(\pi x)|`$, and $`\|v\|^2=[v,v]`$. Then

~~~math
 \begin{aligned}
    \mathcal L_F&=(M-d_F)\bar h_F+\tfrac12\|\nu_F\|^2,
    \\ 0&\le(M-d_F)H_F+\mathcal L_F-F_F(M)\le d_F/2,
    \\ V*(\mu_F-\nu_F)&=h_F-\bar h_F .
 \end{aligned}
~~~

All degree fractions are sufficiently small by (4), (7), (8) and the bound on $M$ from below, increasing $`C_3`$ as needed. More explicitly $d\le M/(10\lambda)$ and $`kb/M\ll\sqrt\delta/(C_3 k)`$. We have

~~~math
         \mathcal L_B\ll\delta u,\qquad
         \mathcal L_A\ll k^2 u .
~~~

The first uses the bound on $`E_B(kN)`$ and the second uses (7)–(8).

Take $`v=\nu_S`$, of mass $h\ge a$. Expanding about $`\nu_A`$ as in the [product comparison](a-saving-for-products-of-two-different-recurrences.md#testing-the-product) gives

~~~math
       [\mu_A,v]-\tfrac12\|v\|^2
                  \le\mathcal L_A-\tfrac12\|v-\nu_A\|^2 .
~~~

The mass correction $`(a-h)\bar h_A`$ was nonpositive. Also

~~~math
        [\mu_B,v]\le [\nu_B,v]+M\bar h_B .
~~~

Since $`\mu_S=\mu_A+r\mu_B`$, completing the square on $`v-\nu_A`$ yields

~~~math
   \mathcal L_S\le\mathcal L_A+
         r\|\nu_B\|\|\nu_A\|+\tfrac12 r^2\|\nu_B\|^2+rM\bar h_B
       \le\mathcal L_A+O(k^2 u\sqrt\delta).
~~~

The linear measure terms satisfy $`(M-h)H_S\le (M-a)H_A+rMH`$. Now apply (4), absorbing $a/2$ by (8). This proves (9).

## Canceling the degree cost by conditioning

Let $T$ be the fitting lattice of $S$ in width $M$ and $\Pi$ the orthogonal projection off its span. Put $`\Gamma=\Pi\Lambda_j(M)`$. Since $T$ is saturated and contained in the order-$`k`$ relations, [conditioning on the lower reading](the-entire-collision-sequence-at-the-full-width.md#conditioning-on-any-coarser-reading) gives

~~~math
           B_k(M)-B_j(M)
                \le h+\ln\sum_{z\in\Gamma} e^{-\|z\|_2^2}.
~~~

Indeed the difference of the words given order-$`j`$ agreement has covariance at most the identity. Its projection has its largest atom at zero by conditioning on the common reading and applying Cauchy–Schwarz. Zero projection suffices for order-$`k`$ agreement. The entropy of the projection is bounded above by the displayed expression by comparison with Gaussian weights.

Choose a minimum determinant sublattice $G$ of $\Gamma$, permitting rank zero. The same Gaussian estimate in the cited proof gives

~~~math
          \ln\sum_{z\in\Gamma}e^{-\|z\|_2^2}\le-\ln\det G+O(h)
~~~

with absolute constant, since both its dual in its span and the orthogonal quotient by it have all sublattice determinants at least one. Lifting $G$ with kernel $T$ supplies a trial for $`C_j(M)`$ with cost at most $`F_S(M)+\ln\det G+\lambda h`$. It follows from (8)–(9) that

~~~math
 \begin{aligned}
       B_k(M)-B_j(M)
          &\le F_S(M)-C_j(M)+\lambda h+O(h)
          \\ &\le r M t+\lambda(h-a)+O(h+k^2u\sqrt\delta).
 \end{aligned}
~~~

Only $\lambda r b\ll k u\sqrt\delta$ remains of the threshold charge. This proves (6), and hence (1). The cancellation uses the same lower-order minimizer twice, first to make the order-$`k`$ relation and then to estimate the conditional probability.

## A finite Abel sum with an exact cutoff

Use an $N^2$-bit prime $p$, $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$ and $N$ sufficiently large. For $1\le k\le N$ let $`I_k`$ indicate (2). Writing $U=e^{-u}$, $`V=e^{-B_1(2N)}`$, $`W_k=e^{-B_k(kN)}`$, both comparisons use integers after clearing binary denominators,

~~~math
         W_k^{2^k}\le U^{k^2 2^k-1},\qquad
         V^{2^{4k}}\le U^{2\cdot2^{4k}-1}.
~~~

The only extra probability beyond the short reading and the tested order is $V$, the same at every order.

There are absolute $`c_1>0`$ and $`k_0`$ such that among $`k_0\le k\le\min(N,c_1/t)`$ the passing orders form an initial interval, possibly empty. In fact (3) shows any passing $`k\ge k_0`$ there forces every positive smaller order to pass. The comparison on $D$ automatically persists at smaller orders. Define

~~~math
      K=\max\{0\le l\le N: I_j=1\ (1\le j\le l)\},\qquad
      A(z)=(1-z)^2\sum_{j=1}^N j z^{j-1} I_j .
~~~

For $z=e^{-\sqrt t}$ we have the uniform formula

~~~math
             \boxed{\displaystyle
   A(z)=1-z^K(1+K(1-z))+O\big(t+e^{-c_4/\sqrt t}\big)}              \tag{10}
~~~

for an absolute $`c_4>0`$. Indeed the first $K$ terms give exactly the main term. Above $K$ the terms below $`k_0`$ have weight $O(t)$, and all remaining possible passing orders exceed $`c_1/t`$. Their combined weight is at most $`O((1+t^{-1/2})e^{-c_1/\sqrt t})`$ by the geometric tail formula. This proves (10).

In particular along **any** inputs with $t\to0$,

~~~math
       A(e^{-\sqrt t})\to 1-(1+y)e^{-y}
          \quad\Longleftrightarrow\quad K\sqrt t\to y
                              \qquad (0\le y\le+\infty),              \tag{11}
~~~

interpreting the limiting expression at infinity as one. This follows from strict increase of the displayed function and $(1-z)/\sqrt t\to1$. This Tauberian converse recovers the cutoff at interior values of the Abel sum as well.

## The remaining uniform bound

Uniform exponential growth of ordinary binary subset sums is equivalent to

~~~math
                     \boxed{\displaystyle \sup_{N,p,x} K\sqrt t<\infty .}
                                                                         \tag{12}
~~~

It is also equivalent to a uniform upper bound strictly below one for $A(e^{-\sqrt t})$. Both remain open.

Under growth $t$ is bounded away from zero by [the single-multiplier argument](an-abel-sum-at-one-multiplier-and-a-tauberian-bound-on-missing-orders.md#why-the-abel-sum-can-approach-one). By identical pairs a passing order must have $(k^2-2^{-k})t\le k\ln 2$, so all passing orders are bounded. Their total normalized Abel weight then stays bounded away from one since $t\le\ln2$.

Under failure take any fixed $R>0$ and use the [simultaneous prime construction](an-abel-sum-at-one-multiplier-and-a-tauberian-bound-on-missing-orders.md#why-the-abel-sum-can-approach-one). For irreducible unit polynomials of arbitrarily small positive log measure $H$ take $`K_0=\lceil 2R/\sqrt H\rceil`$. At the integer reading the limiting log collision rates $`b_j`$ per site satisfy

~~~math
    \max_{j\le K_0}|j b_j/b_1-j^2|\le 2^{-K_0-2},
                               \qquad H/2\lt b_1\le H .
~~~

At fixed polynomial and $`K_0`$ the prime construction gives exact integer collisions through all the indicated orders and lengths for every sufficiently large $N$. It gives the same exactness at order one and length $2N$ by the same norm estimate. Therefore $`t\to b_1`$ and $D\to0$. Taking $N$ sufficiently large after fixing $H$ ensures $`D\le 2^{-4K_0}`$ as well as both tests throughout $`1\le k\le K_0`$. Hence $K\sqrt t\ge R$ for all sufficiently large $N$ at such inputs. Letting $R$ increase while $H$ decreases also makes the Abel sums tend to one, by (11). This proves the equivalences.

A direct obstruction would be a proof that among the first $O(1/\sqrt t)$ orders some comparison in (2) fails. The propagation theorem identifies the entire rectangle of collision counts that has to be controlled if they all pass.
