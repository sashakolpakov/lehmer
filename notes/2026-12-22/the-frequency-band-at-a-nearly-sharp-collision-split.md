# The frequency band at a nearly sharp collision split

Take $n$ elements $`y_i`$ of a finite abelian group $G$. Let $`Y_U`$ be the set of subset sums on a list of sites $U$, and $`X_U`$ the sum using independent fair bits. Each occurrence on the list has its own bit. Write

~~~math
 M(U)=2^{|U|}\Pr(X_U=X'_U)
~~~

with an independent copy. For a uniform ordered pair of disjoint $m$-sets $U,W$, $1\le 2m\le n$, put

~~~math
 \Gamma=m\ln2-\mathbb E\ln\frac{M(U\cup W)}{M(U)M(W)},
 \qquad \epsilon=\Gamma/m,\qquad S=\ln |Y_{[n]}|.
~~~

These are the [collision split and its deficit](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#two-statistics-using-the-same-subsets). We prove the linear estimate

~~~math
                 \boxed{S\le 3m\ln2+O(1+n\epsilon).}                \tag{1}
~~~

Thus $\Gamma\gg mS/n$ if $S\to\infty$ and $m\ln2\le S/4$. To keep the leading coefficient one, put

~~~math
 E=1+n\epsilon\ln\left(2+\frac{m}{n\epsilon}\right),
~~~

with the product interpreted by continuity. Then

~~~math
  m\ln2-\Gamma\le S\le m\ln2+O\left(E\ln(2+n/E)\right).             \tag{2}
~~~

In fact for some integer lattice of relations on the full list, its codimension is $O(E)$ and its log covolume differs from $m\ln2$ by $O(E)$. For the first $n$ powers of $x$ of order at least $n$ in an $n$-bit prime field, if $m=o(n)$ and $\epsilon=o(1)$, there is a nontorsion algebraic unit $\alpha$ reducing to $x$ with

~~~math
    [\mathbb Q(\alpha):\mathbb Q]\ll E,\qquad
             n\ln M_{\rm Mahler}(\alpha)\le m\ln2+O(E).            \tag{3}
~~~

In particular $E$ must tend to infinity in this regime. This constrains how closely the split can approach equality but does not exclude $\epsilon\to0$.

## Two samples give one frequency band on all the sites

Use normalized counting measure on the character group. Write

~~~math
 f_i(\chi)=\tfrac14|1-\chi(y_i)|^2,\qquad
 P_U=\prod_{i\in U}(1-f_i),\qquad I_U=\int P_U=2^{-|U|}M(U).
~~~

The last identity is Fourier inversion on the difference of two sums. For disjoint $U,W$ we have $`P_{U\cup W}=P_U P_W`$. Consequently

~~~math
 D(U,W)=m\ln2+\ln I_U+\ln I_W-\ln I_{U\cup W}
   \ge \max(\ln M(U),\ln M(W))\ge0,
 \qquad I_{U\cup W}\ge 2^{-m}e^{-D(U,W)}.
~~~

The mean of $D$ is $\Gamma$. This also proves the lower bound in (2) since log support dominates negative log collision probability. The main point is that

~~~math
 \Omega=\left\{\chi:\frac1n\sum_i f_i(\chi)\le 1000\epsilon\right\}
        \quad\text{satisfies}\quad
             \frac{|\Omega|}{|G|}\ge \tfrac14 2^{-m}e^{-2\Gamma}.   \tag{4}
~~~

Choose $U$ with $`\mathbb E_W D(U,W)\le\Gamma`$, sampling $W$ uniformly on its complement. Write $r$ for the average of the $`f_i`$ outside $U$. Then $`\mathbb E_W P_W\le(1-r)^m\le e^{-mr}`$. The first inequality follows by averaging any pair of factors in the elementary symmetric mean, which can only increase it. Repeated averaging of the largest and smallest brings all factors to their common mean.

Suppose first $\Gamma\ge 1/100$. At least half the choices of $W$ have $D(U,W)\le2\Gamma$. For each such choice, the integral of $`P_U P_W`$ on $`\sum_{i\in U}f_i>1000\Gamma`$ is at most $`e^{-1000\Gamma} I_W\le 2^{-m}e^{-998\Gamma}`$. On $mr>1000\Gamma$ the integral averaged over **all** $W$ is at most $`e^{-1000\Gamma}I_U\le 2^{-m}e^{-999\Gamma}`$. Elsewhere the two bounds on the sums imply membership in $\Omega$. Hence its measure is at least

~~~math
       2^{-m}\left[\tfrac12(e^{-2\Gamma}-e^{-998\Gamma})
                             -e^{-999\Gamma}\right],
~~~

as required.

For $`0<\Gamma<1/100`$, use the probability measure $\mu$ of density $`P_U/I_U`$. By Jensen,

~~~math
  \mathbb E_\mu(1-e^{-mr})\le 1-\mathbb E_W I_{U\cup W}/I_U
                       \le1-e^{-2\Gamma}.
~~~

Fix one $W$ with $D(U,W)\le\Gamma$. From
$`P_U(1-P_U)\le P_U(1-P_W)+P_W(1-P_U)`$ we obtain

~~~math
      \mathbb E_\mu(1-P_U)\le 2(e^\Gamma-e^{-\Gamma}).
~~~

The probability under $\mu$ of either $mr>1000\Gamma$ or $`\sum_{i\in U}f_i>1000\Gamma`$ is therefore at most $`7\Gamma/(1-e^{-1000\Gamma})<1/2`$. This proves (4) since $`I_U\ge2^{-m}`$. At $\Gamma=0$ the two expectations vanish and $\mu$ is supported on $\Omega$.

## From this band to rank and support

We give the argument on an arbitrary list $L$ of $w$ sites, possibly with repetitions. Use the same band (4), and put

~~~math
           B=\mathbb E_{\chi\in\Omega}\sum_{i\in L} f_i(\chi).
~~~

Let $\Lambda$ be the lattice of integer relations on $L$ and $T$ a largest-rank minimizer of

~~~math
    C_\tau(L)=\min_{T\subseteq\Lambda}
      \{\ln\det T+(w-\mathop{\mathrm{rank}}T)\ln\tau\}.
~~~

Here $\tau>1$ is a sufficiently large **absolute constant**, fixed below, and $`k=w-\mathop{\mathrm{rank}}T`$. We use the [Gaussian lattice argument for the largest binary atom](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel) at a variable Gaussian width. In detail, let $`g_s`$ be the normalized discrete Gaussian on $\mathbb Z$ of weights $e^{-j^2/(2s^2)}$. For all $`s\ge s_0(\tau)`$,

~~~math
 -\ln g_s^{\otimes w}(\Lambda)
   \ge (1-C_\tau' e^{-c_\tau s^2})\ln\det T
                      + k(\ln\tau-1).                              \tag{5}
~~~

Here $`C_\tau',c_\tau>0`$ depend only on $\tau$. For clarity, the projected lattice $\Pi$ of $\Lambda$ off the span of $T$ has $\Pi/\tau$ weakly stable, as is $`\tau T^*`$ in its span. These are the same comparisons with larger and smaller sublattices used in the linked proof. Its theta estimates (2)–(4) use $`\Theta_J(t)=\sum_{v\in J}e^{-\|v\|^2/(2t^2)}`$. As in (6) there, decompose $\Pi$ by minimum slopes at least $\tau$, use width $s/\tau$ on each normalized block and Poisson summation on its weakly stable dual. This gives

~~~math
      \Theta_\Pi(s)\le (\sqrt{2\pi}s/\tau)^k e^k
~~~

for $`s\ge s_0(\tau)`$, since the dual width $\tau/(2\pi s)$ tends to zero. The vectors obtained by projecting the coordinate vectors onto the span of $T$ lie in $`T^*`$ and span it, with lengths at most one. Thus the relative estimate (4) there applies with $a=1/\tau$ and $t=1/(2\pi s)$. Its error coefficient is $`O_\tau(e^{-c_\tau s^2})`$ by the two displayed bounds in its proof, for the small-slope blocks and the logarithmic derivative on single vectors. Consequently

~~~math
   \Theta_{T^*}(t)\le \Theta_{\mathbb Z}(t)^{w-k}
                   (\det T)^{C_\tau'e^{-c_\tau s^2}}.
~~~

Use $`\Theta_\Lambda(s)\le\Theta_T(s)\Theta_\Pi(s)`$ and Poisson summation on $T$ and on $\mathbb Z$, dividing by $`\Theta_{\mathbb Z}(s)^w`$. This proves (5).

In the other direction the Gaussian characteristic function at $u$ in turns is at least $`e^{-2\pi^2s^2\|u\|^2}`$, by pairing opposite terms in Poisson summation, where the norm denotes distance to the nearest integer. Since $`4\|u\|^2\le\sin^2(\pi u)`$, Fourier inversion restricted to $\Omega$ and Jensen give

~~~math
          -\ln g_s^{\otimes w}(\Lambda)
                  \le m\ln2+2\Gamma+\ln4+\tfrac12\pi^2s^2 B.        \tag{6}
~~~

Write $V=\ln\det T$. A fixed $s$ with $`C_\tau'e^{-c_\tau s^2}\le1/3`$ shows $`C_{\sqrt2}(L)\le V+k\ln\sqrt2\le\tfrac32(m\ln2+O(1+\Gamma+B))`$ when $\ln\tau\ge2$. Since $`\ln|Y_L|\le2C_{\sqrt2}(L)`$ by the [projected cube estimate](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube), taking $L=[n]$ gives (1).

For the sharper leading term choose $s^2=C\ln(2+m/(1+B))$ with $C$ a large absolute constant after fixing $\tau$. Dividing (5)–(6) by $`1-C_\tau'e^{-c_\tau s^2}`$ costs $O(1+B)$ on the leading term. Hence

~~~math
 V+(\ln\tau-1)k\le m\ln2+
       O\left(1+\Gamma+B\ln(2+m/B)\right).                         \tag{7}
~~~

Suppose $L$ contains an $m$-set $`U_0`$. For $\pi$ the orthogonal projection off the span of $T$, the lattice $\pi\mathbb Z^w$ has covolume $`1/\det T_0`$, with $`T_0`$ the integer saturation of $T$. Given the projection of a bit vector, at most $`[T_0:T]`$ readings are possible. The projected fair bit vector has covariance $`I_k/4`$. Independent uniform noise on a Voronoi cell of the projected lattice has covariance trace at most $k/4$. Indeed the lattice contains $k$ independent vectors of lengths at most one and nearest-plane rounding in their span has squared error at most $k/4$. The translated cells have disjoint interiors. The Gaussian upper entropy bound therefore gives

~~~math
 m\ln2-\ln M(U_0)\le \mathsf H(X_L)
        \le V+\tfrac k2\ln(\pi_{\rm circ} e),                       \tag{8}
~~~

where $`\pi_{\rm circ}`$ is the circle constant. The lower estimate uses independent addition and the collision bound on entropy. Both statements hold also at $k=0$. Fix $\tau=e^4$. Combining (7)–(8),

~~~math
 k+|V-m\ln2|\ll R,\qquad
 R=1+\Gamma+\ln M(U_0)+B\ln(2+m/B).                               \tag{9}
~~~

For support use the same projected cube argument as above, now bounding the volume of the projected unit cube by $\binom wk^{1/2}$ via Cauchy–Binet and Cauchy–Schwarz on its maximal minors. Packing with the fundamental parallelepiped from any $k$ independent projected coordinate vectors gives

~~~math
       \ln |Y_L|\le V+k\ln2+\tfrac12\ln\binom wk
               \le m\ln2+O\left(R\ln(2+w/R)\right).                 \tag{10}
~~~

On $[n]$ take a set with $`\ln M(U_0)\le\Gamma`$ and use $B\le1000n\epsilon$. This proves (2) and the lattice assertion. For powers as in (3), (7) gives $`b=C_{\sqrt2}([n])/n=o(1)`$. The [identical minimizing lattices theorem (2) and (4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a nontorsion unit reducing to $x$ of log measure at most $b$. Its relation lattice contains $T$ since $\ln\tau$ lies below the growing threshold of that theorem. The rank of its relations is $n-[\mathbb Q(\alpha):\mathbb Q]$ since the first powers span the field. Equations (7) and (9) therefore give (3). Bounded $E$ is impossible along a subsequence since bounded degree and bounded measure give only finitely many monic integer polynomials, and every nontorsion unit has positive log measure.

## Arbitrarily dependent copies of a sample

Take $r\ge1$ uniform $m$-sets $`U_j`$ with any joint law, including equal copies. Their concatenation $L$ satisfies $\mathbb E B\le1000rm\epsilon$. Put

~~~math
        R_r=1+r\Gamma\ln(2+m/(r\Gamma)).
~~~

By concavity and monotonicity of $t\mapsto t\ln(2+c/t)$, (9) and (10) with $`U_0=U_1`$ give

~~~math
  \mathbb E\left|\ln|Y_{U_1}+\cdots+Y_{U_r}|-m\ln2\right|
                  \ll R_r\ln(2+rm/R_r).                            \tag{11}
~~~

For the negative part use $`\ln|Y_L|\ge m\ln2-\ln M(U_1)`$. In particular on a list of powers, for a single uniform $U$ one may take $`Y_{U_j}=x^{h_j}Y_U`$ at additional expected cost at most $`(m\ln2/n)\sum_j|h_j|`$. Indeed first translate the positions modulo the **length** $n$, which preserves uniformity, then change the wrapped entries. Each replacement changes log support by at most $\ln2$. At mean shift $O(n\epsilon)$ this cost is $O(r\Gamma)$.

For example, let $m\to\infty$, $\epsilon\to0$ and $r\le(\epsilon+1/m)^{-1/2}$. Even for this growing number of copies the right side of (11) is $o(m)$, since $r\epsilon\le\sqrt{\epsilon+1/m}$ and $`R_r/m\ll 1/m+\sqrt{\epsilon+1/m}\ln(3/(\epsilon+1/m))`$. This conclusion uses the split for $M$. A comparable linear bound in terms of the peak split alone has not been established here.

## The Abel deficit enters linearly

The band argument actually needs only a small increase in negative log collision probability between two sample sizes. Write

~~~math
 b_j=\mathbb E_{|U|=j}(-\ln I_U),\qquad
        \delta=(b_{2m}-b_m)/m,\qquad
        E'=1+n\delta\ln(2+m/(n\delta)).
~~~

Then

~~~math
 \begin{aligned}
       S&\le 3 b_m+O(1+n\delta),
       \\ k+|V-b_m|&\ll E',\qquad
       0\le S-b_m\ll E'\ln(2+n/E').
 \end{aligned} \tag{12}
~~~

Here $k,V$ come from the same fixed minimizer on the full list at $\tau=e^4$ as above. In particular these estimates permit $m$ well past the change in the collision rate.

Indeed fix **any** $U$ and put $`A=-\ln I_U`$,

~~~math
 d=\mathbb E_W\left[\ln(I_U/I_{U\cup W})+\ln(I_W/I_{U\cup W})\right].
~~~

Both costs are nonnegative. The proof of (4) now gives measure at least $e^{-A-2d}/4$ at threshold $1000d/m$. For $d\ge 1/100$ at least half the $W$ have sum of costs at most $2d$, giving $`I_{U\cup W}\ge e^{-A-2d}`$ and $`I_W\le e^{-A+2d}`$. For smaller $d$, under the same measure $\mu$ the expectation of $1-e^{-mr}$ is at most $1-e^{-d}$, and taking a $W$ with both costs summing to at most $d$ gives $`\mathbb E_\mu(1-P_U)\le 1+e^d-2e^{-d}`$. The same cutoff proves the claim, including $d=0$.

Apply (5)–(7) to the full list with $A$ in place of $m\ln2$, $d$ in place of $\Gamma$ and $B\le1000nd/m$. The Gaussian width in (7) is still sufficient since $A\le m\ln2$. The lower bound in (8) is now exactly $A$ with $`U_0=U`$. This gives the first bound of (12) with $A,d/m$ in place of $`b_m,\delta`$, and

~~~math
    k+|V-A|\ll 1+(nd/m)\ln(2+m^2/(nd)).
~~~

Average over $U$ using $`\mathbb E A=b_m`$, $\mathbb E d=2m\delta$ and concavity. The support bound follows by the first inequality of (10). This proves (12).

For the [finite Abel average and its weights (3)](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#exact-deficit-and-the-location-of-the-change), set

~~~math
  1\le h\le n/4,\quad h\in\mathbb Z,\qquad
          L=\tfrac12\ln2-D_M(e^{-1/h}).
~~~

On $`2h\le j<4h`$ the weight $`w_j`$ is positive and at least $c/h$ for an absolute $c>0$, since $e^{-4}\le e^{-j/h}\le e^{-2}$ and $1-e^{-1/h}\ge(1-e^{-1})/h$. The corresponding increment $`\ln2-\Delta_j`$ is $`b_{j+1}-b_j`$. Hence $`b_{4h}-b_{2h}\ll hL`$. Inserting $m=2h$ into (12) gives

~~~math
 \boxed{S\le 6h\ln2+O(1+nL),\qquad
        k\ll 1+nL\ln(2+h/(nL)).}                                   \tag{13}
~~~

In particular $L\gg S/n$ whenever $S\to\infty$ and $h\le S/(12\ln2)$. At $h=o(n)$ and $L\to0$ the same lifting argument as in (3) gives degree $O(1+nL\ln(2+h/(nL)))$. Estimating only at the change of rate would lose information because the Abel weights vanish near it. Here the entire sampling interval lies to its right.

The same **linear** statement (13) holds for $`L_N=\tfrac12\ln2-D_N(e^{-1/h})`$ and $8h\le n$. Indeed put $`a'_j=j\ln2-\mathbb E_{|U|=j}\ln N(U)`$. For $2j\le n$,

~~~math
              a'_j\le b_j\le a'_{2j}.
~~~

The first inequality holds pointwise. For the second, Cauchy–Schwarz bounds the peak probability on a union of two disjoint $j$-sets by $`\sqrt{I_U I_W}`$. Average negative logarithms. Thus $`b_{4h}-b_{2h}\le a'_{8h}-a'_{2h}\ll hL_N`$ by the same weights on $[2h,8h)$. All conclusions of (13) follow as before. This comparison uses the peak increments on a range of sizes and leaves open a direct linear estimate from one peak split.
