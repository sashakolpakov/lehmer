# Fewer strides for ordinary power windows at every prime

Let $p$ be a sufficiently large prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_n(y)$ for the number of distinct binary sums on $1,y,\ldots,y^{n-1}$, and $A_n(y)$ for minus the natural log of the largest atom under independent fair bits. Thus $\ln Y_n(y)\ge A_n(y)$. Put

~~~math
              N=\ln n,\qquad L=\ln N,\qquad b=\frac{\ln L}{L}.
~~~

## A prescribed list with many successful strides

**Theorem.** There is a list depending only on $n$ of $O(N/\ln L)$ positive integer strides, all at most $O(N^5/L^4)$, on which at least $cN/L$ distinct strides $q$ satisfy

~~~math
     \boxed{\displaystyle
       \mathop{\mathrm{ord}}_p(x^q)\ge n,\qquad
       A_n(x^q)\ge(1/4-o(1))\,b\ln p .}                              \tag{1}
~~~

Here $c>0$ is absolute and the error tends uniformly to zero. This keeps the exponent of the [short windows with prime cubes](../2026-12-18/joining-short-windows-of-ordinary-power-strides-at-every-prime.md#a-shorter-list-using-cubes-of-primes) while reducing the maximum stride from $N^{7+o(1)}$ and guaranteeing many successes.

There is a second list of $O(N)$ strides up to $O(N^5)$ with an absolute exponential estimate on the **union** of the masks. With $`[n]=\{0,\ldots,n-1\}`$ and $I=\bigcup_q q[n]$, the fair binary sum on $x^i$ for $i\in I$ has largest atom at most $\exp(-c'n)$ for an absolute $c'>0$. Each exponent in the union is used only once.

More precisely, for every fixed $0<\epsilon<1/2$ and all sufficiently large $n$, at least one of the following holds on that same second list.

* At least $cN/L$ distinct strides have order of $x^q$ at least $n$ and $A_n(x^q)\ge c_\epsilon n$.
* For at least $cN/L$ distinct primes $\ell$ the union within the block indexed by $\ell$ has largest atom at most $p^{-1+\epsilon}$.

## The two lists

For (1) choose

~~~math
   R=2^{\lfloor\log_2(L/(\ln L)^2)\rfloor},\qquad
   Q=2^{\lceil\log_2((N/L)^4)\rceil},\qquad
   m=\lceil\ln Q/\ln R\rceil.
~~~

For the union estimate choose $R=2$, $Q=2^{\lceil\log_2 N^4\rceil}$ and use the same formula for $m$. In either case use $Q_j=R^j$ for $0\le j<m$ and $Q_m=Q$. Each step ratio is an integer between two and $R$. Put $T=2048 Q N$ and $\kappa=(\ln 2)/8$. Include the following strides.

* For every prime $\ell\in[32N,64N]$ include the block $\ell Q_j$ for $0\le j\le m$.
* For each $0\le j\le m$ include $Q_j a$ for the first $\lceil16N/L\rceil$ primes $a$ in $[\kappa T/Q_j,2\kappa T/Q_j]$.

The second interval starts at or above $2048\kappa N$, so the prime number theorem supplies enough primes uniformly. Both lists have $O((m+1)N/L)$ elements and largest stride $O(QN)$. In the first list $m\sim4L/\ln L$, and in the second $m=O(L)$.

## What a failed block supplies

Use $H(\alpha)=\ln M(\alpha)$ for a unit and $d(\alpha)$ for its degree. Call a unit marked at $y$ if its minimal polynomial vanishes at $y$ modulo $p$. Put $s=b$ in the first test and $s=s_0$ in the second for a sufficiently small constant $s_0>0$ depending only on $\epsilon$.

We first specify success in the two tests. In both we consider only primes $\ell$ with $`\mathop{\mathrm{ord}}_p(x^\ell)\ge n`$. This excludes at most $(1+o(1))N/L$ primes. Indeed any excluded prime divides the order of $x$ and forces it below $64Nn$. The original interval has $(32+o(1))N/L$ primes.

Use the [arbitrary list cost (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) at $\tau=1/\sqrt{\ln(1/s)}$. Write $B_\tau(J)$ for the minimum of

~~~math
         (|J|-\mathop{\mathrm{rank}}M)\tau+\ln\det M
~~~

over integer sublattices $M$ of the kernel of reading at the sites $J$ with weights $x^i$. By the cited inequality, minus the log of the largest atom on any such list is at least $\lambda B_\tau(J)$, where $\lambda=1-o(1)$ in the first test and $\lambda\ge1-\epsilon$ in the second, choosing $s_0$ sufficiently small in terms of $\epsilon$. We take $0<\lambda\le1$.

In the first test a block succeeds if any of its readings at $x^{\ell Q_j}$ has negative log peak at least $\lambda\ln p/(m+1)$. A failure therefore gives $A_n(x^{\ell Q_j})\le sn$ at every index. Also by subadditivity, for $I_\ell=\bigcup_j\ell Q_j[n]$,

~~~math
        B_\tau(I_\ell)\le\sum_j B_\tau(\ell Q_j[n])<\ln p .          \tag{2}
~~~

In the second test success means that some $A_n(x^{\ell Q_j})\ge s_0 n$ or that the negative log peak on $I_\ell$ is at least $(1-\epsilon)\ln p$. A failure again gives both (2) and the individual bounds $A_n(x^{\ell Q_j})\le sn$.

In both cases all orders in a failed block remain at least $n$. Just before a first drop the order would be in $[n,Rn]$, forcing negative log peak at least $cn/R$ by the [cycle bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition). This is impossible since $Rb\to0$ in the first test and $R=2$ with $s_0$ small in the second. The same argument up to the first individual success shows that its index has order at least $n$ in either test.

By (2) apply the [common recurrence on overlaps](../2026-12-18/ordinary-binary-sums-at-overlapping-power-strides.md#a-common-recurrence-on-overlaps) and [degree bound (7)](../2026-12-18/ordinary-binary-sums-at-overlapping-power-strides.md#how-far-a-power-chain-can-go) at $x^\ell$ with step ratios at most $R\le4/(s\ln(1/s))$. They give a nontorsion unit $\alpha_\ell$ such that

~~~math
  \begin{gathered}
     d(\alpha_\ell)\ll n s^{4/3}/\ln(1/s),\qquad
     \beta_\ell=\alpha_\ell^Q,\qquad H(\beta_\ell)\ll s,
     \\ \beta_\ell\ \text{is marked at }x^{\ell Q}.
  \end{gathered}                                                     \tag{3}
~~~

Only the final marking is used. The [degree lower bound for log measure](../2026-12-18/the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing) gives $H(\alpha_\ell)\gg(L/N)^3$. We use throughout the identity $H(z^a)/d(z^a)=aH(z)/d(z)$ for positive integers $a$, by counting extensions of embeddings. Thus

~~~math
       d(\beta_\ell)\ll
         \frac{n s^{7/3} N^3}{Q L^3\ln(1/s)}=o(n/N).                \tag{4}
~~~

For the first list the ratio to $n/N$ is $O(L b^{7/3}/\ln(1/b))=o(1)$. For the second it is $O(1/L^3)$.

## Aligning two terminal readings

Suppose there are at least $16N/L$ failed blocks. Choose two distinct failed primes $\ell,h$ for which $h$ preserves the degree of $\beta_\ell$ and $\ell$ preserves the degree of $\beta_h$. Indeed for a unit of degree $d$ the product of $a-1$ over primes $a$ lowering its degree is at most $d$ by the [prime stride bound](../2026-12-18/prime-strides-with-full-width-binary-growth-at-every-very-slow-prime.md#counting-the-prime-strides-that-preserve-degree). Thus each failed prime excludes at most $(1+o(1))N/L$ others, and counting directed exclusions leaves a pair.

Put $y=x^Q$. The two units $\beta_\ell^h$ and $\beta_h^\ell$ are marked at $y^{\ell h}$. Both have degree $o(n/N)$ and log measure $O(N)$. They are conjugate by the [discriminant comparison (2)](../2026-12-18/joining-short-windows-of-ordinary-power-strides-at-every-prime.md#uniqueness-from-a-single-residue). Indeed the discriminant of the product of distinct minimal polynomials would be a nonzero multiple of $p^2$ with log modulus $o(n)$. After conjugating one unit we have

~~~math
       \beta_\ell^h=\beta_h^\ell=z,\qquad
       K=\mathbb Q(z)=\mathbb Q(\beta_\ell)=\mathbb Q(\beta_h).
~~~

The markings are compatible in $K$. The same Vandermonde bound gives $`\ln|\mathop{\mathrm{disc}}(P_z)|=o(n)`$ for the minimal polynomial $P_z$ of $z$. Thus $p$ does not divide the index of $\mathbb Z[z]$ in the ring of integers of $K$, whose square divides that discriminant. The reduction $z\mapsto y^{\ell h}$ extends uniquely to the ring of integers by clearing that index. Its restrictions to the intermediate orders agree with both given markings, by the same uniqueness.

Choose integers $a,c$ with $a\ell+ch=1$ and set $\gamma=\beta_\ell^a\beta_h^c$. This is a unit and satisfies

~~~math
           \gamma^\ell=\beta_\ell,\qquad \gamma^h=\beta_h,\qquad
           \gamma\longmapsto y.
~~~

In particular $d(\gamma)=d(\beta_\ell)$ and $H(\gamma)=H(\beta_\ell)/\ell\ll s/N$.

## The first crossing on a marked chain

Starting at $\gamma_m=\gamma$, work backwards. If $r_j=Q_{j+1}/Q_j$, the polynomial $P_{\gamma_{j+1}}(X^{r_j})$ vanishes modulo $p$ at $x^{Q_j}$. Some irreducible factor gives a marked $\gamma_j$ there with $\gamma_j^{r_j}$ conjugate to $\gamma_{j+1}$. Write $H_j=H(\gamma_j)$ and $d_j=d(\gamma_j)$. The degree of an $`r_j`$th root increases by at most $r_j$, so $H_j\le H_{j+1}\le r_j H_j$. Also

~~~math
           \frac{H_j}{d_j}
                 =\frac{Q_j H(\alpha_\ell)}{\ell d(\alpha_\ell)} .    \tag{5}
~~~

This identity uses heights only and allows different choices of the backward factors.

The sequence $Q_j/H_j$ is nondecreasing and its step ratios are at most $R$. Its last term exceeds $T$ since $H_m\ll s/N$, taking $s_0$ sufficiently small in the second test. Its first term is below $T$, since $d_0\le Qd_m<n^2$ and hence $H_0\gg(L/N)^3$. At the first index $j$ with $Q_j/H_j\ge T$ we obtain

~~~math
       T\le Q_j/H_j\lt RT,\qquad
       d_j\le\frac{\ell d(\alpha_\ell)}{T H(\alpha_\ell)}
              \ll\frac{n s^{4/3} N^3}{Q L^3\ln(1/s)}
                =o(n/N).                                             \tag{6}
~~~

For the first list this time the ratio to $n/N$ is $O(L b^{4/3}/\ln(1/b))=o(1)$. The second list again gives $O(1/L^3)$.

Use the second part of the prescribed list at this $j$. All its primes $a$ satisfy

~~~math
            \kappa/R\le aH_j\le2\kappa .
~~~

By the prime stride bound all but at most $(1+o(1))N/L$ preserve the degree. At each remaining prime $a$ the unit $\delta=\gamma_j^a$ is marked at $x^{Q_j a}$ and has log measure $aH_j$. Every binary comparison lifts. Indeed a signed difference polynomial $W$ of degree less than $n$ with $W(x^{Q_j a})=0$ modulo $p$ would, if $W(\delta)\ne0$, have norm a nonzero integer divisible by $p$. Yet

~~~math
        \ln|\mathop{\mathrm{Norm}}(W(\delta))|
             \le d_j\ln n+(n-1)H(\delta)
             \le o(n)+2\kappa n<\ln p .
~~~

This also rules out order below $n$ by taking $W=X^i-1$.

By the [native collision ratio (2)](../2026-12-18/a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md), the largest atom squared is at most the collision probability, giving

~~~math
         A_n(x^{Q_j a})=A_n(\delta)
              \ge \frac n2\ln\frac{2}{1+\exp(-(e^{2H(\delta)}-1)/2)}
              \gg n/R .
~~~

This exceeds the target in (1) since $Rb\to0$. For $R=2$ it is at least an absolute constant times $n$.

## Conclusion

If there were fewer than $16N/L$ failed blocks, at least $cN/L$ blocks succeeded. In the first test choose the first successful stride in each. They are distinct because their odd prime parts differ. In the other case (6) already gives at least $cN/L$ distinct successful strides. This proves (1).

In the second test, if at least $16N/L$ blocks failed, (6) gives many individual strides with the absolute exponential bound. Otherwise at least half the successful blocks attain the same one of the two success conditions. Again the first individual successes in different blocks have distinct strides. This proves the two alternatives. Taking $\epsilon=1/4$ gives the absolute estimate on the full union, since adding the unused sites independently cannot increase the peak. A uniform exponential bound at stride one remains open.
