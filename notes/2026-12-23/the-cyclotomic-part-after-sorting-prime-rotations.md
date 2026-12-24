# The cyclotomic part after sorting prime rotations

## The exact excess

Let $G=FC$ be a monic integer polynomial with nonzero constant term, where $C$ is its full cyclotomic part, with repetitions. Fix a prime $q$. At each nonzero $y$ sort the multiplicities of the $q$ roots of $z^q=y$ in $G$ in decreasing order, including zeros. These are the multiplicities at $y$ in columns $0,\ldots,q-1$, as in the [powered layers](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials). At step $j\ge1$ rotate the roots of column $r$ by $`\zeta_j^r`$, for a primitive $q^j$-th root $`\zeta_j`$, then sort the columns again in decreasing order at each position.

Eventually just column zero remains. Write $`R_q`$ for it and $`R_C`$ for its part supported on roots of unity. Throughout, gcd and lcm use monic polynomials over the algebraic closure. For each $m$ prime to $q$ put

~~~math
   c_b(m)=\mathop{\mathrm{mult}}_{\Phi_{mq^b}} C,\qquad
   u_b(m)=\max_{j\ge b}c_j(m),\qquad
   C^\uparrow=\prod_{(m,q)=1}\prod_{b\ge0}\Phi_{mq^b}^{u_b(m)} .
~~~

**Lemma.** The excess polynomial is rational even if the terminal column is not. More precisely,

~~~math
    \mathop{\mathrm{lcm}}(C,R_C)=C^\uparrow,\qquad
    \frac{R_C}{\gcd(C,R_C)}=\frac{C^\uparrow}{C}\in\mathbb Z[T].
                                                                         \tag{1}
~~~

The excess and deficit have equal degrees, with

~~~math
 \boxed{\displaystyle
    \deg\frac{C}{\gcd(C,R_C)}
    =\sum_{(m,q)=1}\varphi(m)\sum_{b\ge0}\varphi(q^b)(u_b(m)-c_b(m))
    \le\frac1{q-1}\sum_{q\mid l}\varphi(l)\mathop{\mathrm{mult}}_{\Phi_l} C
    \le\frac{\deg C}{q-1}.}                                            \tag{2}
~~~

The bound is sharp for $`C=\Phi_{q^b}`$ with $b\ge1$. Moreover the deficit $`C/\gcd(C,R_C)`$ has $q-1$ pairwise coprime conjugate copies whose product divides $C$, allowing copies of the constant one.

## The multiplicities at each step

Powering and rotation preserve the distinction between torsion and nontorsion, so the two parts can be treated separately. To see termination, choose $B\ge0$ such that every ratio of two initial powered positions which is a root of unity of $q$-power order has order dividing $q^B$. Through step $B$ any changes to the positions are by $q^B$-th roots. Thus just before step $B+1$ the same bound on ratios holds. Two different columns meeting in that step would require a ratio of exact order $q^{B+1}$. Consequently every occupied position then has just one nonzero entry after sorting, and all future steps leave it fixed.

Fix a primitive $m$-th root $\gamma$, with $q\nmid m$, and suppress $m$ in the notation. Work at the positions $\gamma\omega$ with $\omega$ of $q$-power order. Taking the $q$-th power permutes the primitive $m$-th roots. Initially the vector at $\gamma$ is the sorted list of $`c_0`$ and $q-1$ copies of $`c_1`$. At $\omega$ of order $q^b$, $b\ge1$, it consists of $q$ copies of $`c_{b+1}`$.

After step $j\ge0$, where zero means the initial sort, the latter description still holds for $b>j$. On $`\omega\in\mu_{q^j}`$ the sorted vector consists of one entry $`d_j(\omega)`$ and $q-1$ copies of $`c_{j+1}`$, sorted together. Here $`\mu_t`$ denotes the group of $t$-th roots of unity. Start with $`d_0(1)=c_0`$. Then

~~~math
  d_{j+1}(\omega\zeta_{j+1}^r)=
  \begin{cases}
     \max(d_j(\omega),c_{j+1}) & r=0,
     \\ c_{j+1} & 0\lt r\lt q-1,
     \\ \min(d_j(\omega),c_{j+1}) & r=q-1 .
  \end{cases}                                                         \tag{3}
~~~

Indeed the displayed destinations enumerate $`\mu_{q^{j+1}}`$ once each. At each destination exactly one source lies in $`\mu_{q^j}`$, and every other source has order $q^{j+1}$ and sends $`c_{j+2}`$. Positions of still higher order receive identical entries from sources of their own order. This proves (3) by induction, also for $q=2$.

At a position of exact order $q^b$ in the $\omega$ coordinate, the terminal multiplicity is therefore

~~~math
                 \max\{d_b(\omega),u_{b+1}\}.
~~~

Indeed all later updates there use $r=0$. For $b=0$ we have $`d_b=c_b`$. For $b\ge1$ the position first appears in (3) with $r\ne0$, so $`d_b\le c_b`$, with equality except possibly at $r=q-1$. Taking the maximum with $`c_b`$ gives $`u_b`$ in every case. This proves (1).

Total degree on torsion is conserved. For (2) use $`u_b-c_b\le\sum_{j>b}c_j`$ and $`\sum_{b<j}\varphi(q^b)=q^{j-1}=\varphi(q^j)/(q-1)`$ for $j\ge1$. Finally any deficit at depth $b\ge1$ has $`\omega\in\zeta_b^{-1}\mu_{q^{b-1}}`$. Take automorphisms raising the $q$-power roots to exponents representing all nonzero residues modulo $q$, and fixing the prime-to-$`q`$ roots under consideration. These exist by the Chinese remainder theorem. For each depth the resulting cosets are disjoint. Every conjugate deficit divides $C$, proving the product assertion.

## Averaging over embeddings

Write $`\mu_C`$ for the counting measure of root angles with multiplicities, and $`\langle\mu_{R_C}\rangle`$ for its counterpart averaged over all embeddings of a common splitting field. Averaging the product assertion gives

~~~math
       (q-1)\langle\mu_{R_C}\rangle-(q-2)\mu_C\ge0 .
~~~

Indeed the averaged deficit multiplied by $q-1$ is dominated by $`\mu_C`$. The displayed difference has mass $\deg C$ and rational weights constant at each primitive order. Thus with the [circle pairing and potential error](a-logarithmic-factor-between-power-loss-and-doubling.md#averaging-with-repeated-and-distinct-factors) for any integral unit polynomial $F$ without torsion roots, the folded resultant inequality applied order by order gives, for $q>2$,

~~~math
     \mathcal B(\nu_F,\mu_C)\ge
      \frac{q-1}{q-2}\mathcal B(\nu_F,\langle\mu_{R_C}\rangle)
          -\frac{\deg C}{q-2}(H_F+\delta_F).
~~~
