# The radial term in an ordinary intersection

## Comparing the two counts

Use the [intersection experiment](one-intersection-of-difference-sets-at-each-binary-width.md#a-finite-test-with-a-window-of-shifts). Thus $n=2^j$, the minimizing prime and multiplier at $n$ are fixed for both readings, $`C_n=nt`$ with $`t=b_j`$, and $`C_{2n}=2nt(1-a_j)`$. For the ordinary subset sums $`A_m`$ put

~~~math
 S_m=\ln|A_m|,\quad B=(A_n-A_n)\cap x^n(A_n-A_n),\quad L=\ln|B|.
~~~

Take the last equal codimension polynomial $G$ from [the prime kernel](which-factors-can-change-the-doubling-loss.md#the-two-nested-polynomials). Write $D=\deg G$, $h=\ln M(G)$, $Y=n(t-h)$ and $\ell=\ln(1/t)$. For the roots of $G$, counted with multiplicity, define

~~~math
 R=\frac12\sum_{G(z)=0}
      \ln^+\left(\frac{\min(n,1/|\ln|z||)}{D}\right),
            \qquad 1/0=+\infty,\qquad \ln^+ u=\max(0,\ln u).
~~~

**Theorem.** There are an absolute integer $K$ and an absolute $\epsilon>0$ with the following property. Discard indices with $`b_{j+K}\le3b_j/4`$. If $`b_j\to0`$, at all sufficiently late remaining indices we have

~~~math
 \boxed{\begin{aligned}
           S_n&=nt+R+O(t^\epsilon Y),
           \\ S_{2n}&=C_{2n}+R+O(t^\epsilon Y),
           \\ L&=2nt\,a_j+R+O(t^\epsilon Y),
              \qquad 0\le R\le Y+O(D).
 \end{aligned}}                                                       \tag{1}
~~~

The same last line holds for the inner intersection and the outer sum in [the window theorem (1)–(3)](one-intersection-of-difference-sets-at-each-binary-width.md#a-finite-test-with-a-window-of-shifts), decreasing $\epsilon$ if necessary. The errors in (1), divided by $nt^{1+\epsilon'}$, are absolutely summable over the retained indices whenever $`0\le\epsilon'<\epsilon`$.

The term $R$ requires no separation of root angles or simple-root assumption. The proof shows why reduction to a single multiplier does not erase this term on the retained indices. The fixed future drop condition excludes the loss of a nontorsion factor even at a much larger penalty on unused dimensions.

## Keeping every nontorsion factor

For a polynomial $F$ write $`f_F(u)`$ for the log covolume of its first $u$ coefficient shifts and $`E_F(u)=f_F(u)-u\ln M(F)`$. Let $G=P C$, where $P$ consists of all the noncyclotomic irreducible factors with multiplicity. Thus $C$ has only roots of unity and may equal one. We have $P(x)=0$ since the [order bound](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) excludes every factor of $C$.

By the [factor comparison (1), (4)–(5)](which-factors-can-change-the-doubling-loss.md#keeping-the-polynomial-fixed), on increasing $K$ if needed we have, for $m=n,2n$ and absolute $\delta,c>0$,

~~~math
 \begin{gathered}
   D\ell\ll t^\delta Y,\qquad Y\ll nt\,a_j,\qquad
           E_G(n)=Y+O(D),\quad E_G(2n)\ll Y,
   \\ 0\le f_G(m-D)+vD-C_m\ll t^cY,\qquad v=(\ln2)/2,\qquad
                             E_C(n)\ll t^cY .                         \tag{2}
 \end{gathered}
~~~

The last inequality is from [the proof for the full cyclotomic factor](which-factors-can-change-the-doubling-loss.md#recovering-the-cost-of-the-full-polynomial). Monotonicity of $`b_j`$ permits any fixed increase of $K$.

Let $`S_m[P]`$ count in logarithms the binary remainders modulo $P$ in the integer polynomial ring. For the same two widths we will show

~~~math
                    S_m\le S_m[P]\le S_m+O(D).                        \tag{3}
~~~

The first inequality follows from $P(x)=0$. For the other take the greatest-rank minimizing lattice $M'$ in the prime kernel at threshold

~~~math
                   u=\tfrac12\ln(m/D)
~~~

instead of $v$. Its rank is at least $m-D$ by nesting the earlier shifts of $G$, and its log determinant is at most $`f_G(m-D)+uD=O(nt)`$. Here $D\ln(m/D)\ll t^\delta nt$ by monotonicity of $y\ln(m/y)$ up to $m/e$ and $D\ll t^\delta nt/\ell$. The lattice is saturated since its index in the saturation divides $p$ and is at most its covolume.

Let $F$ be the monic gcd of the rows of $M'$. Since $M'$ contains every fitting shift of $G$, we have $F\mid G$. The [shift argument for the actual gcd](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) gives

~~~math
                 F(x)=0,\qquad f_F(m-\deg F)\ll nt.
~~~

In detail, adjoin consecutive translates of $M'$ in successively larger ambient widths. Until the next rank increase is one, each increase is at least two, so at most $D$ such steps occur. Each added rank costs at most $u$ in log determinant by projection and comparison with the kernel of that quotient in $M'$. The total added rank is at most $2D$. When the next increase is one the current rational span consists of all fitting multiples of its gcd $F$ by the consecutive shifts argument, since both endpoints occur. Saturation still consists of modular relations because the determinant is $`\exp(O(nt))<p`$. Monic division and monotonicity give the asserted bound.

In particular $F$ has a nontorsion root. By concavity $`E_F(n)\ll nt`$. If $G/F$ also has a nontorsion root, the [difference estimate (6) and fixed future drop argument](which-factors-can-change-the-doubling-loss.md#a-fixed-future-drop) give $`E_{G/F}(n)\ll nt`$ and

~~~math
                    b_{j+K}\le h/2+O(2^{-K}t)\le3t/4
~~~

for a sufficiently large fixed $K$. This is excluded. Hence $P\mid F$.

Now project off $M'$ by $\Pi$. In one modular reading the projections lie in one translate of $`J=\Pi\Lambda_m`$, and the lattice $e^{-u}J$ is weakly stable by testing all extensions of $M'$. After centering and scaling by $e^{-u}$ these projections have norm at most $\sqrt D/2$. Thus there are at most $\exp(O(D))$ different projections per reading by [the Gaussian argument for (9)](../2026-12-19/the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#recovering-the-full-measure-from-the-projected-volume). It uses the centered theta bound in dimension at most $D$, valid also for a lattice of lower rank. Equal projections give a difference in $M'$ by saturation and hence equal remainders modulo $P$. This proves (3).

## Comparing ordinary volumes

For $F=G,P$ let $`Z_m(F)`$ be the volume of the unit cube projected orthogonally off the fitting shifts of $F$. This is measured in orthonormal coordinates with no quotient. Denote by $`R_m(F)`$ the expression defining $R$ with $n,D,G$ replaced by $m,\deg F,F$. For $m=n,2n$ the [radial volume bounds (23)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) give

~~~math
 \begin{aligned}
       \ln Z_m(G)&\le R+O\big(D(1+\ln(1+Y/D))\big),
       \\ \ln Z_m(P)&\ge R_m(P)-O(D).
 \end{aligned}
~~~

Here $`0\le R_m(G)-R\le(D/2)\ln2`$. The [radial lower bound on the determinant (7)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) gives $`R\le E_G(n-D)+O(D)\le Y+O(D)`$. Applied to $C$ it bounds the deleted summands of $R$ by $`E_C(n)+O(D)`$, since replacing the denominator $D$ by $\deg C$ only enlarges them. If $C=1$ nothing is deleted. The retained terms only increase on replacing $D$ by $\deg P$. By (2) we conclude, with some absolute $\epsilon>0$,

~~~math
         \ln Z_m(G)\le R+O(t^\epsilon Y),\qquad
         \ln Z_m(P)\ge R-O(t^\epsilon Y).                            \tag{4}
~~~

For the error use $D\ln(1+Y/D)\ll\sqrt{DY}$. Packing cells of the projected integer lattice at distinct readings gives

~~~math
             S_m\le f_G(m-D)+\ln Z_m(G)+D\ln2
                        \le C_m+R+O(t^\epsilon Y).
~~~

## Lower bound with no projected periods

Apply the [support construction](a-support-lower-bound-at-the-minimum.md#a-recurrence-before-the-suffix) to the reading modulo $P$ at width $m=n,2n$. We detail the choices to distinguish the two polynomials.

* Use the same early minimization over multiples of $G$ with the original $t,Y,D$. Its polynomial $Q$ is divisible by $G$, hence by $P$. The auxiliary lengths are $o(n)$ and the degree $`d_Q`$ is $O(Y/\ell)$.
* At the final width use the greatest-rank minimizing lattice in the kernel of reduction modulo $P$ at threshold $v$. Its cost is at least $`C_m`$ by inclusion of kernels. Its codimension is at most $D$. Indeed at the earlier equal pair for $G$, the prime optimizer consists of fitting multiples of $G$ and so is optimal also in this smaller kernel. All its shifts nest in the new optimizer. The fitting shifts of $Q$ also nest there by the early and final comparison. The reading modulo $P$ is torsion free, with integral kernel by monic division.
* The [entropy bound (13)](a-support-lower-bound-at-the-minimum.md#the-cost-of-extra-relations) therefore gives at least $`C_m-O(t^{1/128}Y+D\ell)`$ at each prescribed center. In the [volume step](a-support-lower-bound-at-the-minimum.md#adding-the-input-volume) project off the shifts of $P$. This is allowed by $P\mid Q$. The projected relation group is zero because the kernel consists exactly of those shifts. The error is $`O(D\ell+\sqrt{D d_Q})`$ by the same estimate with $\deg P\le D$.

Consequently $`S_m[P]\ge C_m+\ln Z_m(P)-O(t^\epsilon Y)`$, decreasing $\epsilon$ if necessary. Equations (3)–(4) prove the two support formulas. The [intersection estimate (2)–(3)](one-intersection-of-difference-sets-at-each-binary-width.md#a-finite-test-with-a-window-of-shifts) gives the last line of (1). Indeed $`2nt\,a_j=(1+O(1/\ell))Y`$ on the retained indices by the fixed polynomial comparison below. Thus its error $O(t^\eta L)$ is $O(t^\eta Y)$. For summability decrease $\epsilon$ below one and integrate $u^{\epsilon-\epsilon'-1}$ over the disjoint intervals $`[b_{j+1},b_j]`$, using (2) and $`a_j\le1-b_{j+1}/b_j`$.

In particular on the retained indices when $`b_j\to0`$,

~~~math
     (1-o(1))\,2nt\,a_j\le L\le (2+o(1))\,2nt\,a_j .
~~~

Indeed $`2nt\,a_j=(1+O(1/\ell))Y`$ by [the fixed polynomial comparison](which-factors-can-change-the-doubling-loss.md#omitting-the-exceptional-indices). These indices alone still detect divergence by (3) there. The estimates identify the extra term in the ordinary count but supply no summable bound on $Y/(nt)$.
