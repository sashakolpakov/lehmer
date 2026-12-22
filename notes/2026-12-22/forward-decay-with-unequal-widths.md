# Forward decay with unequal widths

## A cut retaining the marked root

For monic integer polynomials $F$ with unit constant coefficient let $`d_F`$ be the degree, $`H_F=\ln M(F)`$ and $`E_F(v)`$ the log volume of the first $v$ coefficient shifts minus $`vH_F`$. Use the capped maximum

~~~math
 \mathcal L_F(v)=\max_{0\le\nu\le v+d_F,\ \int\nu=d_F}
       \left(\mathcal B(\nu,\mu_F)-\tfrac12\mathcal E(\nu)\right).
~~~

Here $`\mu_F`$ is the sum of the Poisson probabilities at the roots $z$ folded to $`z/\max(1,|z|)^2`$, with point masses for boundary roots. On the circle in turns use $`V(x)=-\ln|2\sin(\pi x)|`$, the pairing $`\mathcal B(f,g)=\int (V*f)\,dg`$ and the energy $\mathcal E(f)=\mathcal B(f,f)$. The quantities for $F=1$ are zero.

Take $t\to0$, a positive integer width $n$, $\ell=\ln(1/t)$ and $X=nt$. Suppose $G$ is such a polynomial with a nontorsion root $\alpha$, and for a fixed $C\ge1$,

~~~math
 \begin{gathered}
   H_G\le Ct,\qquad D=d_G\le CX/\ell,\qquad E_G(n)\le CX,
   \\ \Lambda=\min\{\mathcal L_F(n): F\mid G,\ F(\alpha)=0\}.
 \end{gathered}                                                       \tag{1}
~~~

Use a list of $1\le s\le Q=4t^{-1/4}$ positive integer strides $q\le Q$. Each input $`B_q\mid G`$ contains $\alpha$ and satisfies

~~~math
                \mathcal L_{B_q}(n)\le\Lambda+\xi X,
                                      \qquad 0\le\xi\le1 .
~~~

The strides can repeat, with sums and inputs indexed by the list. Sort the powered layers together. Thus for each $y\ne0$ the multiplicity at $y$ in $`V_j`$ is the $`j`$th largest entry among all multiplicities in $`B_q`$ at $z$ with $z^q=y$, counting every pair $(q,z)$ separately. The outputs are monic integral by Galois invariance. Extend the list by ones.

Fix $0\lt a\lt b\lt1/4$. Suppose

~~~math
             V_j(\alpha^q)\ne0
             \qquad\text{for every stride and every integer }
                         t^{-a}\le j\le t^{-b}.                      \tag{2}
~~~

**Theorem.** There is a $\kappa=\kappa(a,b)>0$ such that at some integer $j$ in (2), for

~~~math
       R_q=\gcd(B_q,V_j(T^q)),\qquad S_q=B_q/R_q ,
~~~

we have $`S_q(\alpha)=0`$ for every stride and

~~~math
 \boxed{\displaystyle
       \sum_q E_{R_q}(n)+
          \sum_q\big(\mathcal L_{S_q}(n)-\Lambda\big)
               \ll_{C,a,b}(\xi+t^\kappa)sX .}                         \tag{3}
~~~

Both sums are nonnegative by (1) and Jensen's inequality. This extends the [dyadic rank comparison](the-count-when-the-width-exponent-tends-to-one.md#geometric-decay-on-successive-dyadic-intervals) when the retained side is known. The width given to that side is $n-\lfloor n\sqrt t\rfloor$. Its relative loss will be at most $\sqrt t$, so the estimate does not need an additive $sX/\ell$.

## Widths and sorting

Write $`E_F=E_F(n)`$ and $`L_F=\mathcal L_F(n)`$. In the proof, unmarked implied constants are absolute for sufficiently small $t$ depending on $C,a,b$. Let $v=\lfloor n\sqrt t\rfloor$. The [density formula (6)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#passing-from-a-fourier-cutoff-to-the-shift-determinant) gives, at any width $u$ sufficiently large compared with $`d_F`$,

~~~math
 \begin{gathered}
   E_F(u)\le\mathcal L_F(u)=u\delta_F+\tfrac12\mathcal E(\nu_F)
                                  \le E_F(u)+d_F/2 ,
   \\ V*(\mu_F-\nu_F)=h_F-\delta_F,\quad h_F\ge0,\quad \int h_F=\delta_F ,
 \end{gathered}                                                       \tag{4}
~~~

where $`\nu_F`$ is the maximizing density. For each $F\mid G$,

~~~math
       d_F\ell\ll E_F(v),\qquad
       \mathcal L_F(\lceil 8n/t\rceil)\ll E_F(v),\qquad
       \mathcal L_F(n-v)\ge(1-\sqrt t)L_F .                           \tag{5}
~~~

Indeed $n\sqrt t\to\infty$ by $1\le D\le CX/\ell$. For nonconstant $F$, we have $`\ln(v/d_F)\ge \ell/3`$ eventually. Use $\lfloor t^{-1/4}\rfloor$ disjoint blocks of $`d_F`$ consecutive powers modulo $F$, which fit at this width. Each is an integral basis. The [block bound in the proof of (5)](../2026-12-21/removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#width-bounds) gives at least half the degree times the logarithm of the number of blocks in log volume. The linear correction at that shorter width is at most $`Ct^{3/4}d_F`$. Monotonicity of the excess gives the first estimate. Now apply [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since $\ln((8n/t+1)/v)=O(\ell)$. For the last estimate mix the optimizer at $n$ with the constant density $`d_F`$ in proportions $1-v/n$ and $v/n$. The mixture is admissible at $n-v$, and the objective is concave with value zero at that constant.

Set $w=2sn$ and $\Gamma=sX$. For any list $`F_q\mid G`$ on our strides let $`V_i(F)`$ denote its sorted outputs. Then

~~~math
       \sum_i\big(E_{V_i(F)}(w)+d_{V_i(F)}\big)
                                      \ll\sum_q E_{F_q}.              \tag{6}
~~~

To check the error in [the sorting and interleaving argument (5)](one-sorted-list-for-all-the-prime-powers-of-a-collision-polynomial.md#a-single-list-of-all-incoming-powers), retain the actual total degree $`D'=\sum_q d_{F_q}`$ in place of $sD$. The sum of the layer log measures is at most $CsQt$. Sorting at common width $2w$ costs at most $D'CsQt$ and leaves at least $w$ shifts since $D'\le sD\le w$. Before sorting, [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) for integer strides bounds the sum of the layer excesses at $2w$ by $`\sum_q E_{F_q}(4qw)+D'CQt`$. Now $4Qw\le8n/t$ eventually, $CsQt=o(1)$, and (5) absorbs the entire degree term, proving (6).

For the original inputs put

~~~math
       W_i=E_{V_i}(w)+d_{V_i},\qquad T_j=\sum_{i\ge j} W_i .
~~~

Thus $`T_1\ll_C\Gamma`$. At any rank in (2) write $`A=V_j`$. The sorted outputs from $`R_q`$ are $j$ copies of $A$ followed by $`V_{j+1},V_{j+2},\ldots`$, since each multiplicity is capped at the $`j`$th largest. In particular

~~~math
                            T_j\ll\sum_q E_{R_q}                     \tag{7}
~~~

by (6). For the $`S_q`$ the list consists of $`V_i/A`$ for $i\lt j$ followed by ones, by subtracting that same multiplicity with a floor at zero.

## Interaction at the selected rank

Use the optimizing density $`\nu_q`$ of $`S_q`$ at $n-v$, with mean error $`\delta_q\ll L_{S_q}/n`$ by (4). Put

~~~math
      Z_0=\sum_q L_{S_q},\qquad
      P_j^*=\sum_{i\le j}\sqrt{W_i},\qquad
      \rho=\sum_q(\pi_q)_*\nu_q,\qquad U=\sqrt{\mathcal E(\rho)},
~~~

where $`\pi_q`$ multiplies by $q$ on the circle. The mass of $\rho$ is at most $sD$ and its density at most $2sn$ by averaging over preimages. Pushing the potential bounds in (4) gives

~~~math
     V*\rho\le\sum_{i\lt j} V*\mu_{V_i}-(j-1)V*\mu_A+\sum_q q\delta_q.
~~~

Indeed $`\sum_{l=0}^{q-1}V((x+l)/q)=V(x)`$, and the pushed root measures give the powers with summed multiplicities. Their total is exactly the sum for the sorted list from $`S_q`$. For a nonnegative bounded density $f$ of mass $B$, (4) at $w$ implies

~~~math
   -\sqrt{2\mathcal E(f)\mathcal L_F(w)}-B\delta_F
      \le\mathcal B(f,\mu_F)
      \le\sqrt{2\mathcal E(f)\mathcal L_F(w)}+\|f\|_\infty\delta_F .
~~~

This is Cauchy–Schwarz on the two optimizing and test densities, followed by the bounds on $`h_F`$. Integrate the pushed inequality against $\rho$. The positive terms have total density error at most $`2snT_1/w=T_1`$ and the negative term costs at most $`jsD W_j/w`$. We obtain

~~~math
       U^2\ll U(P_j^*+j\sqrt{W_j})+T_1+jW_j+(sDQ/n)Z_0 .
~~~

Absorb half the square, take a square root and use the lower pairing bound with $F=A$. This gives

~~~math
 \mathcal B(\rho,\mu_A)\ge
   -O\left(\sqrt{W_j}P_j^*+jW_j+\sqrt{T_1W_j}+
                                  (sDQ/n)Z_0\right).
~~~

In particular $`\sqrt{W_j(sDQ/n)Z_0}\le (W_j+(sDQ/n)Z_0)/2`$. By the kernel identity the left side equals $`\sum_q\mathcal B(\nu_q,\mu_{A(T^q)})`$.

Each $`A(T^q)/R_q`$ is coprime to $`S_q`$, even with repeated roots. It has degree at most $QsD$ and log measure at most $CsQt$. By the [folded resultant bound](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) the sum of its pairings with $`\nu_q`$ is bounded above by

~~~math
     sD\cdot CsQt+QsD\sum_q(Ct+\delta_q)
                             \ll_C \sqrt t\,(\Gamma+Z_0),
~~~

since $`sQD/n\ll_C\sqrt t`$. Thus the lower bound for $`\mathcal B(\rho,\mu_A)`$ transfers to $`\sum_q\mathcal B(\nu_q,\mu_{R_q})`$ with this further error.

Let $`\omega_q`$ optimize for $`R_q`$ at $v$. Test the sum $`\nu_q+\omega_q`$ for $`B_q`$ at $n$, as their masses and caps add. The objective at that sum is

~~~math
 \mathcal L_{S_q}(n-v)+\mathcal L_{R_q}(v)
    +\mathcal B(\nu_q,\mu_{R_q})
    +\mathcal B(\omega_q,\mu_{S_q}-\nu_q).
~~~

The last term is at least $`-D\delta_q`$ by (4). In particular we keep the actual maximum $`L_{B_q}`$ on the upper side of this test. Using (5) and $`\sum_q L_{B_q}\le s\Lambda+\xi\Gamma`$, we get for an absolute $`c_0>0`$,

~~~math
 \begin{aligned}
 Z_0+c_0\sum_q E_{R_q}
   \le {}&s\Lambda+\xi\Gamma+O_C(\sqrt t\,(\Gamma+Z_0))
     \\ &+O\left(\sqrt{W_j}P_j^*+jW_j+\sqrt{T_1 W_j}\right).
 \end{aligned}
~~~

By (2) the marked root belongs to each $`S_q`$, so $`Z_0-s\Lambda\ge0`$ by (1). Write $`Z_0=(Z_0-s\Lambda)+s\Lambda`$ in the error and absorb the first part since $`s\Lambda\ll_C\Gamma`$. It follows that

~~~math
 \begin{aligned}
    0\le Z_0-s\Lambda+\sum_q E_{R_q}
        \le {}&O_C((\xi+\sqrt t)\Gamma)
              \\ &+O\left(\sqrt{W_j}P_j^*+jW_j+\sqrt{T_1 W_j}\right).
 \end{aligned}                                                       \tag{8}
~~~

The constant on the second line is absolute, independently of $C$.

## Quantitative decay of the tail

For integers $h\ge0$ let $\theta=2^{-1/2}$ and

~~~math
     M_h=\sum_{2^h\le i\lt2^{h+1}}W_i,\qquad
     C_h=\sum_{r=0}^h\theta^{h-r}M_r,\qquad A_h=T_{2^{h+1}} .
~~~

Use the consecutive dyadic intervals entirely inside (2). At each such interval take a rank $j$ there with $`W_j\le 2^{-h}M_h`$. Then $`jW_j\le2M_h`$ and $`\sqrt{T_1 W_j}\le t^{a/2}T_1`$. By Cauchy–Schwarz on each interval,

~~~math
       \sqrt{W_j}P_j^*\le\sum_{r=0}^h\theta^{h-r}\sqrt{M_h M_r}
                            \ll C_h ,
~~~

using $`2\sqrt{M_h M_r}\le M_h+M_r`$ and $`M_h\le C_h`$. Since $`A_h\le T_j`$, (7) and (8) give

~~~math
  A_h+Z_0-s\Lambda+\sum_q E_{R_q}
       \le K C_h+O_C((\xi+t^{a/2})\Gamma)                            \tag{9}
~~~

for an absolute $K$. Here the divisors and $`Z_0`$ refer to this interval's chosen rank.

Set $`U_h=A_h+C_h/2`$. Since $`A_{h-1}-A_h=M_h`$ and $`C_h=\theta C_{h-1}+M_h`$,

~~~math
             U_{h-1}-U_h=M_h/2+(1-\theta)C_{h-1}/2\gg C_h .
~~~

Thus (9) gives $`U_h\le K'(U_{h-1}-U_h)+O_C((\xi+t^{a/2})\Gamma)`$ for an absolute $K'>0$. Rearrange and iterate with ratio $\theta'=K'/(1+K')\lt1$. The initial quantity is $`O_C(\Gamma)`$ and the number of intervals is $(b-a)\ell/\ln2+O(1)$. Consequently at the last interval

~~~math
     C_h\le2U_h\ll_C(\xi+t^\kappa)\Gamma,\qquad
     \kappa=\min\left\{a/2,\frac{(b-a)\ln(1/\theta')}{\ln2}\right\}>0 .
~~~

Returning to (9) at its chosen rank proves (3). The proof uses (2) to keep the lower bound on every $`L_{S_q}`$. It gives no assertion that the required ranks must miss the marked images in an arbitrary list.
