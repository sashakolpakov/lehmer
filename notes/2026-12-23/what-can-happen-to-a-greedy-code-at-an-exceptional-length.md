# What can happen to a greedy code at an exceptional length

## A restriction on simultaneous growth

Use the [ordinary winning input and the two counts](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#the-two-counts-separately). Thus $x$ is a multiplier of order at least $n^3$ at an $n^3$-bit prime minimizing the size of the binary support $`A_n`$ on the first $n$ positions, over all such pairs. Put

~~~math
  A_v=\sum_{i=0}^{v-1}\{0,x^i\},\qquad S_v=\ln|A_v|,\qquad
  S=S_n,\quad s=S/n,\quad \ell=\ln(1/s).
~~~

For $0\le h\le n$ put $q=n+h$, $`J_h=x^{-q}(A_n-A_n)\cap(A_n-A_n)`$ and $`b=\ln|J_0|`$. Let $`K_h`$ count the translates of $`x^{-n}A_n+x^h A_n`$ by elements of $`A_h`$ retained in any greedy packing, skipping each translate that meets an earlier retained one. At the winning algebraic lift with minimal polynomial $P$, let $`F_v`$ be the [weighted gcd](a-submodular-formula-for-all-alphabets.md#one-chain-of-polynomial-divisors) at price $\ln\sqrt2$ in the scalar kernel at width $v$. Write $`F=F_n`$ and $`H_R=\ln M(R)`$ for log Mahler measure.

**Theorem.** For $s$ sufficiently small and $n$ sufficiently large, uniformly over the choices above,

~~~math
       \boxed{\displaystyle
        \ln K_h\le(q H_F-S)_++O(b/\ell).}                            \tag{1}
~~~

This bound has no condition on the next three doublings. More precisely, there is an absolute $\eta>0$ such that at least one of the following holds,

~~~math
 \boxed{\begin{aligned}
       &\ln |J_h|\ll s^\eta b,
       \\ &\ln K_h\le\big(q(H_F-H_{F_{4n}})-S\big)_++O(b/\ell).
 \end{aligned}}                                                      \tag{2}
~~~

In particular whenever $`H_F-H_{F_{4n}}\le s/2`$, the lesser log count is $O(b/\ell)$. By the [packing identity (1)](a-greedy-code-and-the-zero-paths-at-one-cut.md#the-packing-and-the-two-state-counts), this gives

~~~math
    \ln K_h=(S_{n+q}-2S)_++O(b/\ell),\qquad
    \ln |J_h|=(2S-S_{n+q})_++O(b/\ell).                               \tag{3}
~~~

Thus failure of this precision would require losing more than half the original rate in the weighted log measures. The estimates do not exclude such losses.

## Volumes on every divisor of the fitted polynomial

Use $k$ for the codimension of the ordinary optimizer at width $n$. By the [ordinary bounds and lifting argument](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#two-separated-copies-of-the-ordinary-word) and the [excess bound (6)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#passing-through-the-quotient-at-a-minimum), we have, decreasing $\eta$ if needed,

~~~math
    \deg F\le k\ll s^\eta b,\qquad
    0\lt S-nH_F\ll b,\qquad
    E_F(n-\deg F)\ll b,\qquad
    \ln(|5A_n|/|A_n|)\ll s^\eta b .
~~~

Here $`E_F`$ is the log covolume of the indicated number of coefficient shifts minus that number times $`H_F`$. Binary partitions through length $4n$ agree before and after reduction.

For each monic divisor $R$ of $F$, let $`K_R(t)`$ be the image of the cube $[-1/2,1/2]^t$ by remaindering modulo $R$ in the power basis. Its volume is $`Z_R(t)`$. Write $`U_R`$ for multiplication by the variable modulo $R$. The characteristic polynomial of this map is $R$. We use volume one in dimension zero. Take $n\le m\le n+2k$ and suppose $m\le q\le2n$. We claim

~~~math
   \boxed{\displaystyle
      \ln Z_R(m+q)=
       \ln\mathop{\mathrm{vol}}\big(K_R(m)+U_R^qK_R(m)\big)+O(b/\ell)
        =\ln Z_R(m)+qH_R+O(b/\ell).}                                 \tag{4}
~~~

In particular this estimate holds even if the shift excess of $R$ itself is much larger than $b$.

We will split volumes of centrally symmetric convex bodies under linear surjections, measuring the volume in the source by the product of the chosen base and fiber measures. For a body $K$ of dimension $d$ and a projection $\pi$, its volume is within a factor $2^d$ in either direction of

~~~math
                 \mathop{\mathrm{vol}}(\pi K)
                    \mathop{\mathrm{vol}}(K\cap\ker\pi).
~~~

Indeed every nonempty fiber is contained in a translate of twice the central section by subtraction of one point. Over the half-sized projected body, every fiber contains a translate of half the central section by convexity.

For $R=F$ the [volume increment bound (4)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#changing-the-length) gives

~~~math
                 \ln Z_F(m+q)-\ln Z_F(m)
                            \le qH_F+O(b/\ell).
~~~

Use at most two steps. The shift excess stays $O(b)$ by concavity, $\ln(n/\deg F)\gg\ell$, and $k\ln(2+b/k)\ll b/\ell$. Project the remainder spaces for $F$ onto those for $R$. The kernel is invariant under $`U_F`$ and the characteristic polynomial there is $F/R$. If $`L_t`$ denotes the central section of $`K_F(t)`$ in this kernel, then

~~~math
                  L_{m+q}\supseteq L_m+U_F^q L_m
~~~

by disjointness of the two blocks. By [expansion inside the slices (4)](volume-growth-in-a-pair-of-projections.md#expansion-inside-the-slices), $`\mathop{\mathrm{vol}}L_{m+q}\ge e^{qH_{F/R}}\mathop{\mathrm{vol}}L_m`$. Splitting the two volumes for $F$ by the projection therefore gives $`\ln Z_R(m+q)-\ln Z_R(m)\le qH_R+O(b/\ell)`$. The two-block body in (4) lies in $`K_R(m+q)`$ and has volume at least $`e^{qH_R} Z_R(m)`$ by the same expansion estimate. This proves (4).

If $R$ has a nontorsion root, then

~~~math
                          \ln Z_R(m)\ge S-O(k).                       \tag{5}
~~~

Indeed every nontorsion root of $R$ is an algebraic unit, so its first $n$ positions have at least $e^S$ distinct binary readings by [minimality](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial). Translating the initial unit cell by the corresponding integer remainders gives disjoint cells up to boundaries inside a translate of twice the zonotope. The same proof gives $`\ln Z_R(m+q)\ge S_{m+q}-O(k)`$ when $P\mid R$, since the chosen unit itself can then be used.

## Projecting an intersection

For monic polynomials $E\mid A\mid F$, let $\pi$ be reduction from $A$ to $E$ and put

~~~math
  K=K_A(m),\qquad
  L=K\cap U_A^{-q}K .
~~~

The letter $A$ without a subscript now denotes a polynomial. We claim that

~~~math
           \ln\mathop{\mathrm{vol}}(\pi L)
                      =\ln Z_E(m)-q H_E+O(b/\ell).                   \tag{6}
~~~

First use the map $`(x,y)\mapsto(x+U_A^q y,y)`$ on $K\times K$. Its determinant is one, the projection onto the first component is $`K+U_A^q K`$, and its central fiber in $y$ is $L$. Splitting volumes and applying (4) gives

~~~math
               \ln\mathop{\mathrm{vol}} L
                    =\ln\mathop{\mathrm{vol}} K-q H_A+O(b/\ell).
~~~

The same map on the square of $`K_0=K\cap\ker\pi`$ gives, by expansion on $\ker\pi$,

~~~math
           \ln\mathop{\mathrm{vol}}(L\cap\ker\pi)
                      \le\ln\mathop{\mathrm{vol}} K_0-q H_{A/E}+O(k).
~~~

After splitting the volumes of $L,K$ along $\pi$ we get the lower bound in (6). For the upper bound, $`\pi L\subseteq K_E(m)\cap U_E^{-q}K_E(m)`$, so repeat the first calculation for $E$.

## The difference between the two readings

At fixed $q$ use the [pair recurrence lemma](the-two-projections-of-a-pair-recurrence.md#the-graph-on-a-quotient) and choose a consecutive equality at some $m\in[n,n+2k]$. The orthogonal complement $W$ of the weighted pair optimizer at this width has normalized volume $\mathcal V(W)$ satisfying

~~~math
                  \ln|A_n+x^q A_n|\ge
                          \ln\mathcal V(W)-O(s^\eta b).               \tag{7}
~~~

This is the [pair cost comparison (4) and padding argument](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#the-cost-of-the-pair-kernel). Here $\mathcal V(W)$ is the volume of the image of the centered unit cube by a matrix of basis rows for $W\cap\mathbb Z^{2m}$. Indeed the orthogonal projection onto $W$ followed by evaluation on these rows multiplies volume by the covolume of that lattice, as in the [normalized projection](volume-growth-in-a-pair-of-projections.md#the-normalized-projection).

We can suppose $q\ge m$. Otherwise the $q-n$ missing positions are fewer than $2k$ and disjointness of the translates gives $`\ln K_h\le h\ln2=O(k)`$, which proves (1) and the second alternative in (2).

As in the lemma, let $`V_R`$ be the space of length-$`m`$ sequences satisfying recurrence $R$, and $T$ the shift. Both projections of $W$ are $`V_A`$ for a monic $`A\mid F_m\mid F`$, and its two single-channel subspaces are $`V_C`$ with $C\mid A$. Consider the map

~~~math
               \Phi:W\to V_A,\qquad
                  (v,w)\longmapsto w-T^q v .
~~~

It preserves integrality because the shift of a sequence of integers satisfying the monic recurrence $A$ remains integral. It also commutes with simultaneous shifts. Thus there are monic integral divisors $B,E$ of $A$ such that

~~~math
   \ker\Phi=\{(v,T^q v):v\in V_B\},\qquad
   \mathop{\mathrm{im}}\Phi=V_E,\qquad
       BE=AC,\qquad F_{m+q}\mid B .                                   \tag{8}
~~~

Indeed the first projection of the kernel and the image are rational shift-invariant subspaces of $`V_A`$, hence recurrence spaces as in the [proof of the lemma](the-two-projections-of-a-pair-recurrence.md#the-invariant-spaces). Taking characteristic polynomials of the shift on $W$, first by $\Phi$ and then by the first projection, gives $BE=AC$. The last inclusion follows because the scalar optimizer at $m+q$ contains the pair optimizer on the two disjoint blocks. Thus the graph on the scalar modes for $`F_{m+q}`$ lies in $W$, including multiplicities. In particular $P\mid B$.

We prove

~~~math
       \boxed{\displaystyle
        \ln\mathcal V(W)\ge
                S_{m+q}+\ln Z_E(m)-qH_E-O(b/\ell).}                  \tag{9}
~~~

Start an integer basis of $W\cap\mathbb Z^{2m}$ with a basis of the kernel there, possible by saturation. The kernel basis can be obtained from the basis of integral $`V_B`$ taking the first $\deg B$ values freely. Evaluation on those rows identifies the first output coordinates with remaindering $f+X^q g$ modulo $B$, where $f,g$ are the two input words. The projected output body therefore has volume at least $`\exp(S_{m+q}-O(b/\ell))`$ by (4) and the observation after (5).

For the central fiber of this projection take any $u\in L$ from (6). Choose centered cube inputs with remainders $`-U_A^q u,u`$ modulo $A$, possible by definition of $L$. The kernel rows vanish on these inputs. Each of the remaining rows $(v,w)$ gives the pairing of $\Phi(v,w)$ with $u$. Indeed the pairing of a recurrence sequence with a remainder uses its initial $\deg A$ entries, and the shift $T$ is adjoint to multiplication by the variable for this pairing. Since $`\Phi(v,w)\in V_E`$, the pairing factors through the remainder $\pi u$ modulo $E$. The images of the remaining basis rows form a full-rank sublattice of the integral sequences in $`V_E`$. In initial-value coordinates their determinant has absolute value at least one. Thus the central fiber has volume at least $`\mathop{\mathrm{vol}}(\pi L)`$. Splitting the output volume and using (6) proves (9).

## The lost log measure

By [the packing calculation](a-greedy-code-and-the-zero-paths-at-one-cut.md#proof-by-disjoint-translates),

~~~math
   \ln K_h=S_{n+q}-\ln|A_n+x^q A_n|+O(s^\eta b),\qquad
   \ln |J_h|=2S-\ln|A_n+x^q A_n|+O(s^\eta b).
~~~

Using (7), (9) and $`S_{m+q}\ge S_{n+q}`$ gives

~~~math
             \ln K_h\le qH_E-\ln Z_E(m)+O(b/\ell).                   \tag{10}
~~~

If $`H_E=0`$, the zonotope contains a unit cell, so this is $O(b/\ell)$. Otherwise (5) gives (1), since $E\mid F$.

If $`H_C>0`$, the [two-projection volume bound (5)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#the-two-alternatives-for-the-projection) and (5) here give $\ln\mathcal V(W)\ge 2S-O(k)$. This is the first alternative in (2). If $`H_C=0`$, then (8) gives

~~~math
                H_E=H_A-H_B\le H_F-H_{F_{m+q}}\le H_F-H_{F_{4n}} .
~~~

Applying (10) as before gives the second alternative, proving the theorem.

## Every sufficiently short insertion

There exists an absolute $`c_0>0`$ such that (3) holds unconditionally for

~~~math
                            0\le h\le c_0 n.                           \tag{11}
~~~

In particular this permits $`H_F-H_{F_{4n}}>s/2`$. As above $`q<m`$ gives $`\ln K_h=O(k)`$, and $`H_C>0`$ gives $`\ln |J_h|\ll s^\eta b`$. When $q\ge m$ and $`H_C=0`$, we show that $`H_E=0`$ throughout (11), so (10) gives $`\ln K_h\ll b/\ell`$.

Suppose instead $`H_E>0`$. Since $`K_h\ge1`$, (5) and (10) give

~~~math
                  S-O(k)\le\ln Z_E(m)\le (n+h) H_E+O(b/\ell).
~~~

Write $Q=F/E$. By (8), $`H_Q\ge H_B>0`$. Since $`H_E\le H_F\le s`$,

~~~math
          (S-nH_F)+n H_Q=S-nH_E\le hs+O(b/\ell).
~~~

Also $`E_E(m-\deg E)\le\ln Z_E(m)-(m-\deg E)H_E\ll hs+b/\ell`$, where $`E_E`$ denotes the shift excess of the polynomial $E$. This follows from the [complementary Gram identity](the-volume-of-the-projected-cube-from-the-radial-lengths.md#the-radial-term-with-both-inequalities) since orthogonal projection of the unit cube has volume at least one. The same excess at $n$ is at most twice as large by monotonicity and concavity. The [excess bound (6) and quotient comparison (12)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#disappearance-forces-a-fixed-drop-in-two-doublings) give

~~~math
         E_F(n)\ll S-nH_F,\qquad
         E_Q(n)\ll E_F(n)+E_E(n)+k\ll hs+b/\ell .
~~~

Now a nontorsion root of $Q$ is a trial at the original length. By the [recurrence volume bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) and minimality,

~~~math
                     S\le nH_Q+O(E_Q(n)+k)\ll hs+b/\ell .
~~~

We have $b\ll S$ by the overlap estimate. For sufficiently small $s$ the last term is absorbed, giving $h\gg n$. Taking $`c_0`$ small enough proves (11).
