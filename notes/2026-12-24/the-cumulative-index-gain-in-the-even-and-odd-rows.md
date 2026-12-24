# The cumulative index gain in the even and odd rows

## The inequality and the disjoint positions

Use the [retained inputs and lift](the-index-gain-from-several-rows-of-a-sparse-progression.md#the-row-counts-and-the-suborders). Thus $n=2^j$, $p$ is an $n$-bit prime, $x$ has order at least $n$ and

~~~math
   S(I)=\ln\left|\sum_{i\in I}\{0,x^i\}\right|,\qquad
   S=S([0,n)),\qquad s=S/n.
~~~

Write $`s_j`$ for the minimum rate at this length. We assume $`s_j\to0`$, $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$ and $`s\le(1+O(1/j))s_j`$. Let $\alpha$ be the lifted nontorsion unit, of degree $d$ and log Mahler measure $H$. Put

~~~math
        X=S-nH,\qquad L=\ln(1/H),\qquad W=XH^{1/3}/L .
~~~

Here $H\sim s$, $`0<X\ll S/j`$, $d\ll W$ and $d\ln n=o(S)$. Through width $n$ all binary partitions at $x$ and $\alpha$ agree by the norm test.

At stage $i$ put

~~~math
 \begin{aligned}
   t_i&=2^i,\quad \beta_i=\alpha^{t_i},\quad O_i=\mathbb Z[\beta_i],
        \quad e_i=[\mathbb Q(\alpha):\mathbb Q(\beta_i)],
   \\ u_i&=t_i/e_i,\quad d_i=d/e_i,\quad b_i=u_i H,\quad
         m_i=n/t_i,\quad X_i=X/e_i .
 \end{aligned}
~~~

Here $`d_i,b_i`$ are the degree and log Mahler measure of $`\beta_i`$. At each step either $`e_i`$ doubles or $`u_i`$ doubles, by the tower law. Given an integer $h\ge0$, use the index set

~~~math
       \mathcal J=\{0\le i\lt h:e_{i+1}=e_i\},\qquad
       Q_i=[O_i:O_{i+1}]\quad(i\in\mathcal J),\qquad
       \mathcal I_h=\sum_{i\in\mathcal J}e_i\ln Q_i .
~~~

Thus $`\#\mathcal J=\log_2 u_h`$. In particular an arbitrarily long string of degree drops contributes no error to the following bound.

**Theorem.** There are absolute constants $C$ sufficiently large and $c>0$ sufficiently small such that, uniformly for every terminal stage satisfying

~~~math
                  u_h\le c\min(1/H,S/X),                            \tag{1}
~~~

the following construction works. All $`t_i`$ through this stage divide $n$ since $`t_h=e_h u_h\le cd/H=o(n)`$. At stage zero begin with the one active row of all $n$ positions. At stage $i$ each active row consists of $`a+t_i k`$ with $`0\le k<m_i`$ and a single residue $`0\le a<t_i`$. Split each row according to the parity of $k$.

* At a degree drop keep both children active.
* At $i\in\mathcal J$ keep only the even child active. Set aside the first $`l_i=\lceil C X_i/H\rceil`$ positions of the odd child and discard its remaining positions.

Let $I$ consist of all the positions set aside and all positions in the terminal active rows. These pieces are disjoint. The number of active rows at stage $i$ is $`e_i`$, and $`l_i\le m_{i+1}`$ by (1). Put

~~~math
          S_h^*=\ln\left|\sum_{k=0}^{m_h-1}\{0,x^{t_h k}\}\right|,
      \qquad
          \epsilon_H=\frac{(\ln L)^2}{L}+\frac{Ld}{X}+L\sqrt H=o(1).
~~~

Then

~~~math
 \boxed{\begin{aligned}
        |I| &= n/u_h+\sum_{i\in\mathcal J} e_i l_i
                 \le n/u_h+O((X/H)\ln u_h),
        \\ S(I)&\ge e_h S_h^*+\mathcal I_h-O(X\epsilon_H)
               \ \ge\ nH+\mathcal I_h-O(X\epsilon_H),
          \\ S&\ge e_h S_h^*+\mathcal I_h+d\ln u_h-O(W).
 \end{aligned}}                                                       \tag{2}
~~~

The second line holds with exact injectivity on the product of all terminal sets of distinct readings and suitable sets of distinct readings of the shortened odd rows. Only the latter sets need to be restricted.

In fact for $i\in\mathcal J$ put

~~~math
        J_i=\{a\in O_{i+1}:\beta_i a\in O_{i+1}\},\qquad
        D_i=\ln\left|\sum_{k=0}^{l_i-1}\{0,\beta_{i+1}^k\}
                                        \bmod J_i\right| .
~~~

Here reduction is applied to the whole sumset. Then

~~~math
 \boxed{\displaystyle
       0\le\sum_{i\in\mathcal J} e_i(\ln Q_i-D_i)
                     \ll X\epsilon_H .}                              \tag{3}
~~~

This estimates the total missing log index in the [even and odd row inequality](../2026-12-23/interleaved-binary-rows-and-the-index-of-the-squared-unit.md#a-bound-at-the-original-width), with all independent children followed at degree drops. Applying a separate $o(X)$ estimate at each stage would leave the cumulative error uncontrolled.

The largest allowed dyadic value of $`u_h`$ tends to infinity and can be reached since $`e_i\le d`$. At this value $`|I|=o(n)`$ and $S(I)\sim S$ by (2). Indeed $`(X/S)\ln u_h\le (X/S)\ln(S/X)\to0`$. The last line of (2) bounds the index from above. There is no lower estimate here forcing $`\mathcal I_h`$ to be a fixed fraction of $X$.

## Separating the readings and the volumes

For a monic unit polynomial $P$ write $`E_P(v)`$ for the log covolume of the first $v$ coefficient shifts minus $v\ln M(P)$. Write $`P_i`$ for the minimal polynomial of $`\beta_i`$. We use the [retained lift bounds](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift), in particular $`E_{P_0}(n)\ll X`$ and the lower bound $(1-o(1))H$ on the log Mahler measure of every nontorsion unit of degree at most $n$.

At a degree drop the two readings on the children are independent over $`\mathbb Q(\beta_{i+1})`$ in the sense that $`a+\beta_i b`$ determines $a,b$ in that field. At $i\in\mathcal J$ the identity $`O_i=O_{i+1}+\beta_i O_{i+1}`$ gives $`[O_{i+1}:J_i]=Q_i`$. Choose one odd-child reading per residue modulo $`J_i`$ on its shortened interval. Reducing the parent reading modulo $`O_{i+1}`$ determines this chosen odd reading, and subtraction then determines the even reading. Iterating from the root proves the claimed injection and

~~~math
                   S(I)\ge e_h S_h^*+\sum_{i\in\mathcal J} e_iD_i .
~~~

At the terminal stage $`S_h^*\ge m_h b_h`$ by the [native bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) if the rate is small, and immediately otherwise by taking $c$ small enough. Also $`e_h m_h b_h=nH`$.

For the last line of (2) let $`F_i`$ denote the log volume of the centered power zonotope on $`m_i`$ positions in the integral power basis of $`O_i`$. At a degree drop $`F_i=2F_{i+1}`$, because $`O_i=O_{i+1}\oplus\beta_i O_{i+1}`$ and the two cubes use disjoint coefficients. Otherwise each child's zonotope has log volume $`F_{i+1}+\ln Q_i`$ in parent coordinates, so Brunn–Minkowski gives

~~~math
                   F_i\ge F_{i+1}+\ln Q_i+d_i\ln2 .
~~~

Use $`F_0=S+O(W)`$ and $`F_h\ge S_h^*-d_h\ln2`$ as in the [one-stride volume proof](the-index-gain-from-several-rows-of-a-sparse-progression.md#a-direct-volume-comparison). Indeed $`m_i/d_i=n/(u_i d)\to\infty`$ throughout. Multiply each step by $`e_i`$ and telescope. This proves the last bound of (2), independently of (3), and gives

~~~math
                         \ln Q_i\le 2X_i\quad(i\in\mathcal J).         \tag{4}
~~~

## The estimate at one powered unit

We now work at stage $j'=i+1$ following any $i\in\mathcal J$. For this section abbreviate

~~~math
    t=t_{j'},\quad e=e_{j'},\quad u=u_{j'},\quad
    \beta=\beta_{j'},\quad b=b_{j'},\quad D=d/e,\quad Y=X/e .
~~~

Thus $`Y=X_i`$. We show

~~~math
      \ln Q_i-D_i \ll Y\left(\frac{\ln^2 Q}{Q}
                     +\frac{d}{X}Qb+\frac dX+\sqrt H\right),
                     \qquad Q=c_2 L/b,                              \tag{5}
~~~

where $`c_2>0`$ is a sufficiently small absolute constant.

Write $`P_{j'}(T)=B(T^a)`$ with $a$ maximal, $\gamma=\beta^a$, $d'=D/a$ and $Y'=Y/a$. Thus $B$ is the minimal polynomial of $\gamma$, of log measure $b$, and $d'/Y'=d/X\ll H^{1/3}/L$. Let $`M=\lceil C_2Y'/H\rceil`$ with $`C_2`$ sufficiently large and fixed. Then $4atM\le n$ by (1) after reducing $c$. We have

~~~math
                            E_B(2M)\ll Y'.                            \tag{6}
~~~

Indeed the first $4atM$ power columns of $\alpha$ include $ea$ disjoint lists of $4M$ columns at $\gamma$ scaled by $1,\alpha,\ldots,\alpha^{ea-1}$. Their bases together have nonzero integral determinant since $[\mathbb Q(\alpha):\mathbb Q(\gamma)]=ea$. Cauchy–Binet bounds the log row volume of the full list below by $ea$ times the log row volume of one list at $\gamma$. By complementary minors this gives

~~~math
        ea E_B(4M-d')\le E_{P_0}(4atM-d)+db-dH\ll X ,
~~~

proving (6). This argument does not require $4M\ge d$.

Use the [stable multiple construction (4)–(5)](the-index-gain-from-several-rows-of-a-sparse-progression.md#a-multiple-for-the-powered-unit) at $\gamma$ with budget $Y'$ and power height $b$. The width interval is $[M,2M]$, the penalty is a fixed $`0<\lambda\le10^{-6}`$ and $c\le\lambda/10$. Its only inputs here are (6), $d'=o(Y')$ and the retained height comparison up to degree $n$. This gives a monic cyclotomic product $`C_*`$, possibly empty, of degree $f$, and a width $w\in[M,2M]$ with $g=w-d'-f\sim w$ and

~~~math
 E_{B C_*}(g)+(\lambda-b)f\le E_B(w-d')\ll Y',
       \qquad f\ln(g/f)\ll V:=E_{C_*}(g)\ll Y'.                       \tag{7}
~~~

The terms involving $f$ are zero at $f=0$. In particular $f\ll Y'/L$ and $\ln(g/f)\ge L-O(1)$ for $f>0$. The dual determinant and increment bounds of that construction hold at $w$.

## The averaging primes after a substitution

We give a quantitative version of the [mixed estimate](the-index-gain-from-several-rows-of-a-sparse-progression.md#averaging-with-reciprocal-prime-weights). The crucial bound is

~~~math
        V+\ln|\mathop{\mathrm{Res}}(B,C_*)|
             \ll Z+d'+Y'\sqrt H,\qquad
        Z=Y'\frac{\ln^2 Q}{Q}+d'Qb .                                 \tag{8}
~~~

Assume $f>0$. First note that for every integer $m\ge1$,

~~~math
            [\mathbb Q(\alpha):\mathbb Q(\alpha^m)]\mid m .
~~~

In fact, for degree loss $E$ the relative norm $z$ of $\alpha$ satisfies $z^m=(\alpha^m)^E$. Bézout applied to $z,\alpha^m$ gives an element of $\mathbb Q(\alpha^m)$ with $`m`$th power $(\alpha^m)^{\gcd(E,m)}$. It is a nontorsion unit of log measure at most $H\gcd(E,m)/E$ by absolute height. A proper divisor of $E$ here would contradict the retained height comparison.

For any odd prime $q$ put $`r_q=[\mathbb Q(\gamma):\mathbb Q(\gamma^q)]`$. We have $`r_q<q`$, since equality would give a further substitution in $B$. Thus $`r_q\mid q-1`$. Indeed the same relative norm and Bézout give a $`q`$th root of $\gamma^q$ in $\mathbb Q(\gamma^q)$, so adjoining $\gamma$ gives either a trivial extension or the extension by a primitive $`q`$th root of unity. On the other hand $`ea r_q\mid taq`$ by the preceding paragraph, hence $`r_q\mid u`$. In particular $`r_q`$ is a power of two.

Use the primes $Q\le q\le2Q$ with the largest power of two dividing $q-1$ at most $`C_3\ln Q`$. There are $\gg Q/\ln Q$ of them by the prime number theorem. The excluded class is $1$ modulo the first power of two above $`C_3\ln Q`$, and costs at most $`Q/(C_3\ln Q)+1`$ integers. Take $`C_3`$ sufficiently large. Thus $`r_q\ll\ln Q`$ throughout this list.

Set $l=\lfloor g\sqrt H\rfloor$ and $v=g-l$. Use the [capped optimizer notation and inequalities](the-index-gain-from-several-rows-of-a-sparse-progression.md#averaging-with-reciprocal-prime-weights), with $\nu$ the optimizer for $B$ at width $v$, $`\rho_q`$ its pushforward by multiplication by $q$ on the circle, and $\mathcal B$ the circle pairing. We have $`\|\nu\|^2\ll Y'`$ and $`\delta_B\ll H`$. For the minimal polynomial $`B_q`$ of $\gamma^q$, the powered list repeats each root $`r_q`$ times. Hence the potential error of $`\rho_q/r_q`$ for $`B_q`$ is at most $`q\delta_B/r_q`$. It is admissible at width $v$ by its mass and cap. Also

~~~math
                       r_q E_{B_q}(v)\ll Y' .
~~~

Indeed the [powered-layer inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) gives an upper bound $`E_B(2qv)+d'qb`$ using row width $2v>d'$. This is $O(Y')$ by (6), $d' L\ll Y'$ and the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since $\ln Q=O(L)$ and $\ln(v/d')\gg L$. Testing the capped maximum with $`\rho_q/r_q`$ gives

~~~math
       \|\rho_q\|^2\le
         2r_q^2\big(E_{B_q}(v)+d'/(2r_q)\big)+2d'q\delta_B
                       \ll r_qY'.
~~~

Distinct primes give disjoint powered lists by absolute height. The resultant and the two potential errors bound their mutual pairing above by $O(d'Qb)$ since $b\ge H$. Thus the squared norm of the average pushforward is $O(Z)$.

As in the [cyclotomic correction (8) and mixed term (10)](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#the-prime-strides), write $`C_*=\prod_k\Phi_k^{c_k}`$ and $`C'_q=\prod_k\Phi_k^{c_{qk}}`$. Then

~~~math
      C_*(T)\mid C_*(T^q)C'_q(T^q),\qquad
      \deg C'_q\le f/(q-1),\qquad \mathcal L_{C'_q}(v)\ll V/q .
~~~

The last estimate uses the second through penultimate powered layers and $`E_{C_*}(2qv)\ll V`$ by the same angular comparison, now with $\ln(g/f)\gg L$. These comparisons have absolute constants for $`0<c_2\le1`$ once $H$ is sufficiently small for that fixed $`c_2`$.

The quotient in the divisibility has degree $O(qf)$ and is cyclotomic. Its pairing against $\nu$ is at most $`O(qf(b+\delta_B))`$. Use the sine product on the composed factors and replace the two cyclotomic measures paired against $`\rho_q`$ by their optimizers at $v$, at cost $O(d'V/v)$ by their potential errors. Pairing with the correction optimizer costs $`O(\sqrt{r_qY'V/q})`$ by Cauchy–Schwarz. Average the other optimizer pairing over the selected primes, using the bound on the average pushforward. This proves

~~~math
     \mathcal B(\nu,\mu_{C_*})\ge
                -O\big(\sqrt{ZV}+fQb+d'V/v\big).
~~~

Here $`\mu_{C_*}`$ is the folded root measure. Testing the capped maximum for $`B C_*`$ at $g$ with $\nu$ plus the optimizer for $`C_*`$ at $l$ yields

~~~math
 E_{B C_*}(g)\ge E_B(v)+E_{C_*}(l)
        -O\big(\sqrt{ZV}+fQb+d'V/v+d'+f\big).
~~~

Indeed the unused mixed term is bounded below by $`-f\delta_B`$. We have $`E_{C_*}(l)\gg V`$ by the angular comparison since $\ln(l/f)\ge\tfrac13\ln(g/f)$, with the degree error absorbed using disjoint power bases. Also $`E_B(w-d')-E_B(v)\ll Y'(f+l)/v`$ by concavity. In (7) we can therefore absorb the terms in $fQb$ and $f$ by taking $`c_2`$ sufficiently small, since $`Qb=c_2L`$ and $V\gg fL$. The terms in $d'V/v$ and $Y'f/v$ are $o(V)$. Absorbing the square root at cost $O(Z)$ proves $V\ll Z+d'+Y'\sqrt H$. The resultant inequality gives

~~~math
     \ln|\mathop{\mathrm{Res}}(B,C_*)|
       \le f(b+\delta_B)-\mathcal B(\nu,\mu_{C_*})
       \ll Z+d'+Y'\sqrt H .
~~~

This proves (8), including the case $`C_*=1`$ with left side zero. The constants can be chosen in the following order. Fix $\lambda$, then take $`C_2`$ large in the construction of the multiple, then $C$ large compared with $`C_2`$ and $c$ sufficiently small for (1). Finally take $`c_2`$ small in (8). The estimates use no constants depending on $a,e,t$ or the number of stages.

## Returning to the shortened odd row

Put $`C^\sharp(T)=C_*(T^a)`$ and $`G=P_{j'} C^\sharp`$. At width $aw$ the dual determinant and increment estimates hold with the same penalty by [orthogonal splitting](../2026-12-23/a-longer-starting-width-for-doubling-at-small-measure.md#returning-to-all-residues). We have

~~~math
 \begin{aligned}
     E_{C^\sharp}(ag)&=aV=o(Y),
     \\ \ln|N_{\mathbb Q(\beta)/\mathbb Q}(C^\sharp(\beta))|
                  &= a\ln|\mathop{\mathrm{Res}}(B,C_*)| .
 \end{aligned}
~~~

The first error is uniform because $Q\gg L$, $`Qb=c_2 L`$ and $Ld/X=o(1)$. The second identity uses $[\mathbb Q(\beta):\mathbb Q(\gamma)]=a$.

Use the [one-translate argument (8)–(9)](the-index-gain-from-several-rows-of-a-sparse-progression.md#one-binary-translate-for-every-ideal) with $G$ at width $`l_i=\lceil C Y/H\rceil`$. To check its hypotheses, $`aw\asymp C_2Y/H`$, so $`aw/l_i`$ is sufficiently small. We have $\deg G=o(aw)$ and the cyclotomic log determinant through width $`l_i`$ is at most $`(1+l_i/(ag))E_{C^\sharp}(ag)=o(l_i H)`$ by subadditivity. Also $`l_i b\gg Y\gg D L/H^{1/3}`$ and $`\ln[O_{i+1}:J_i]\le 2Y\le l_i b/2`$ by (4). The argument uses irreducibility of $`P_{j'}`$ over $\mathbb Q$, regardless of the degree of $\alpha$. Thus the shortened row modulo $`J_i`$ contains a translate of the image of $`C^\sharp(\beta)O_{i+1}`$. Its missing log index is at most the log norm displayed above. Multiplying (8) by $a$ proves (5).

Finally $`b=b_{i+1}`$ doubles from one term of $\mathcal J$ to the next, even across arbitrarily many intervening degree drops. Reading the terms backwards, $Q$ starts at least a constant times $L$ and doubles. Thus

~~~math
       \sum_{i\in\mathcal J}\frac{\ln^2 Q}{Q}
                       \ll \frac{(\ln L)^2}{L},\qquad
       \#\mathcal J=O(L).
~~~

For the second term in (5) one must also sum $Qb$. The choice $`Q=c_2L/b`$ by itself gives $O(L^2 d/X)$ in the normalized error. This is $o((\ln L)^2/L)$ since $d/X\ll H^{1/3}/L$. The remaining terms cost $O(Ld/X+L\sqrt H)$. As $`e_iY=X`$ at every charged step, summing (5) gives (3), completing (2).

These estimates account for the actual index contribution even when almost all positions of an odd row are removed. A lower bound on the index or another source of growth sufficient for uniform exponential growth is still missing.
