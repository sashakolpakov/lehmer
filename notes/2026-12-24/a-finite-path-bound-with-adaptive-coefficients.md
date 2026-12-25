# A finite path bound with adaptive coefficients

## The estimate in a prime cycle

Use any $`x\in\mathbb F_p^\times`$, integer $n\ge1$, mask $A\subseteq[0,n)$, symmetric set $`0\in U\subseteq\mathbb F_p`$ and $s>0$. Write $`r(X)=\ln|X|`$, $d(a)=r(U+aU)-r(U)$. Fix $C>0$ and integers $u,v$ with $`|u|,|v|\le Cn`$. Take **arbitrary** nonzero field elements $c,c'$ with $\lambda=c x^u+c'x^v\ne0$. Put $w=v-u$. Mark the integers of $A$ and draw an edge from $i$ to $i+w$ for each $i\in A+u$. Let $N$ count paths of positive length joining consecutive marks, including loops at marks if $w=0$, as in the [path formula (9)](the-rank-of-projections-with-several-moving-powers-in-each-entry.md#a-path-count-for-two-powers).

For integer $L\ge1$ use expressions with at most $10(L+1)$ leaves, each a translate $A+h$ with $`|h|\le 10(C+1)(L+1)n`$, joined by unions and intersections. For each expression $E$ use the same letter for its mask and write $`X_E`$ for its field set obtained by replacing the leaves by $x^hU$ and using

~~~math
         X\vee Y=X+Y,\qquad X\wedge Y=2X\cap 2Y .
~~~

Here $qX$ for a positive integer in a sumset denotes repeated addition. Define

~~~math
    e=\mathcal E_L=\max_E\max\Big\{
      \big|r(X_E)-s\cdot |E|\big|,\ r(16 X_E)-r(X_E)\Big\}.
~~~

The following inequality holds for every choice of these data.

~~~math
 \boxed{\begin{aligned}
  |2r(U)-r(U+\lambda U)-sN|
      \le{}&\min(d(c),d(c'))+2s|A|/L
            \\ &+5L^2 d(c'/c)+60L^2\mathcal E_L .
 \end{aligned}}                                                       \tag{1}
~~~

In particular take $A,U$ from a [return at a retained minimizing pair](the-rank-of-projections-with-several-moving-powers-in-each-entry.md#two-finite-rank-bounds), with $S=ns$, $`|A|/n\to t`$. For each fixed $L$ the [lattice formula (3)–(4)](the-rank-of-projections-with-several-moving-powers-in-each-entry.md#translating-unions-and-intersections) gives $`\mathcal E_L=o(S)`$ in probability, uniformly since there are finitely many expression shapes and the shifts are covered simultaneously. Its representatives use precisely the operations above, and all bounded sumset orders have the same limiting dimension. Therefore with probability tending to one, simultaneously over the shifts and coefficients,

~~~math
 \left|\frac{r(U+\lambda U)}S-2t+\frac Nn\right|
   \le \frac{\min(d(c),d(c'))}S
        +\inf_{L\ge1}\left(\frac{2t}L+
                         5L^2\frac{d(c'/c)}S\right)+o(1).            \tag{2}
~~~

Indeed truncating the infimum to $`L\le L_0`$ costs at most $`2t/L_0`$ and then $`L_0`$ can grow sufficiently slowly. This proves (9) there for all adaptive coefficients of cost $o(S)$, with no root-of-unity exception when $\lambda\ne0$. The cost term inside the infimum gives a cube-root bound at small relative cost. This estimate alone does not force a positive discrepancy.

## Comparing finite sets

Write $\rho(X\mid Y)=r(X+Y)-r(Y)$ and $`\sigma_j(X)=r(jX)-r(X)`$ on symmetric sets containing zero. We use

~~~math
 \begin{aligned}
  \rho(X\mid Z)&\le\rho(X\mid Y)+\rho(Y\mid Z),
  \\ \rho(X+X'\mid Y+Y')&\le\rho(X\mid Y)+\rho(X'\mid Y')
                                   +\sigma_3(Y)+\sigma_3(Y').
 \end{aligned}                                                       \tag{3}
~~~

The first follows by inserting opposite elements of $Y$ into one representation of each sum in $X+Z$. In particular $`\rho(aX\mid Z)\le\sigma_{a+1}(X)+\rho(X\mid Z)`$ for a repeated sumset. For the second inequality add every pair in a largest fiber of $Y+Y'$ to one pair in $(X+Y)\times(X'+Y')$ representing each total. The resulting pairs are distinct and lie in $(X+2Y)\times(X'+2Y')$. Now $`r(X+2Y)\le r(X+Y)+\sigma_3(Y)`$ by the first inequality, and likewise for the primed sets.

For $D=X\wedge Y$ we have

~~~math
 \begin{aligned}
     r(D)&\ge r(X)+r(Y)-r(X+Y),
     \\ r(jX\cap jY)&\le r(X)+r(Y)-r(X+Y)+\sigma_{j+1}(X)+\sigma_{j+1}(Y),
     \\ \rho(Z\mid D)&\le\rho(Z\mid X)+\rho(Z\mid Y)+\sigma_4(X)+\sigma_4(Y).
 \end{aligned}                                                       \tag{4}
~~~

For the first take differences from one pair in a largest fiber of addition. For the second add $(z,-z)$ with $z\in jX\cap jY$ to one pair per sum. For the last do the same with $z\in D+Z$, obtaining $r(D+Z)\le r(3X+Z)+r(3Y+Z)-r(X+Y)$. Use (3) and the first inequality.

Use the same symbols below for position masks and their field expressions, writing $`|E|`$ for mask size and $r(E)$ for field log size. Unions and intersections of masks correspond to $\vee,\wedge$ in the field, and $`T_0`$ translates by $w$ on masks and multiplies by $x^w$ in the field. Thus $`r(E)=s|E|\pm e`$ and $`\sigma_j(E)\le e`$ for $j\le16$ on the allowed expressions.

Set $\gamma=-c'/c$, $`T=\gamma T_0`$ on the field and $P=1-T$, invertible by hypothesis. Write $a=d(\gamma)=d(c'/c)$ and $\delta(E)=\rho(\gamma E\mid E)=\rho(E\mid\gamma E)$. For an expression with $b$ leaves,

~~~math
                         \delta(E)\le b(a+4e).                        \tag{5}
~~~

Each leaf costs $a$. A join costs at most the sum of the two costs plus $2e$ by (3). For a meet apply the last line of (4) to its multiple by $\gamma$, contained in twice either scaled constituent. By (3) this costs at most the sum plus $4e$.

Put $V=A+u$ on positions, $V=x^u U$ in the field, and $W=A$ on positions, $W=U$ in the field. We estimate

~~~math
                      Z=r(V)+r(W)-r(W+PV).
~~~

Replacing $W$ by $c^{-1}W$ changes this by at most $d(c)$ by the first inequality in (3), yielding $2r(U)-r(U+\lambda U)$. Reversing every edge interchanges $u,v$ without changing $N$, so either pivot is available.

## Paths reached from a mark

Let $`B_1=V\cap W`$ and $`B_{j+1}=V\cap(W\cup T_0 B_j)`$ on positions, using the corresponding field expressions. Write $`B=B_L`$. We have $`B\subseteq W\cup T_0 B`$ on positions. The number $`|W\cap T_0 B|`$ is exactly the number $`N_L`$ of paths in the test of length at most $L$, by following edges back to the first mark. The remaining paths use disjoint runs of at least $L+1$ edges, so $`N-N_L\le |A|/(L+1)`$.

In the field $B\subseteq 2V$. By (3), inserting $PB$ and then replacing $TB$ by $`T_0 B`$,

~~~math
  r(W+PV)\le r(W+PB)+r(V)-r(B)+e
      \le r(W+B+T_0 B)+\delta(B)+r(V)-r(B)+e.
~~~

Since $`|W|+|B|-|W\cup B\cup T_0B|=N_L`$, this gives

~~~math
                        Z\ge sN_L-2L(a+4e)-4e .                      \tag{6}
~~~

## Trimming the far end and counting backwards

Use the field set $K=V\wedge P^{-1}W$. By (4), $Z\le r(K)$ and $`\sigma_5(K)\le2e`$ by the bound on $10V\cap10P^{-1}W$. We have $K\subseteq2V$, $PK\subseteq2W$ and $TK\subseteq K+2W$.

Define the masks $`E_0=V`$ and $`E_{j+1}=V\cap T_0^{-1}(E_j\cup W)`$. Each $`E_j`$ has $2j+1$ leaves. We have

~~~math
       \rho(K\mid E_L)\le e+L(L+1)(a+4e)+6Le .                       \tag{7}
~~~

Indeed $\rho(K\mid V)\le e$. The meet inequality in (4) bounds $`\rho(K\mid E_{j+1})`$ by $`3e+\rho(T_0K\mid E_j+W)`$. Since $`T_0K\subseteq\gamma^{-1}(K+2W)`$, (3) bounds the last cost by $`\rho(K\mid E_j)+3e+\delta(E_j\cup W)`$. Sum and apply (5).

Put $`E=E_L`$. At a marked position in $E$ the forward edges must reach a mark within $L$ steps or continue for $L+1$ edges without an intervening mark. In the latter case the runs from different such marks are disjoint. Thus
$`|W\cap E|\le N+|A|/(L+1)`$.

Use the decreasing masks

~~~math
 C_j=\bigcap_{i=0}^{j-1}T_0^i E
      =E\cap\bigcap_{i=1}^{j-1}T_0^i V\qquad (1\le j\le L).
~~~

Indeed a preceding edge leading to a position in $E$ also survives the trimming. Use the **second** expression with $2L+j$ leaves for its field set. On positions $`C_{j+1}=C_j\cap T_0 C_j`$. Also
$`|T_0 C_L\setminus C_L|\le |A|/L`$, since $`C_L`$ requires $L$ consecutive surviving edges and the outgoing ends not followed by a surviving edge correspond to disjoint runs of at least $L$ edges. These assertions include the zero step, where this last difference is empty.

Write $`Z_j=K\wedge C_j`$ in the field. We have $`r(K)\le r(Z_1)+\rho(K\mid E)`$ by (4). For $`j<L`$ we claim

~~~math
  r(Z_j)-r(Z_{j+1})\le
      s\big(|W\cap C_j|-|W\cap C_{j+1}|\big)+\delta(C_j)+12e.         \tag{8}
~~~

Indeed $`Z_j\subseteq2C_j`$, $`PZ_j\subseteq4W`$, and hence $`Z_j\subseteq4W+2TC_j`$. By (3) its cost relative to $`W+T_0 C_j`$ is at most $`4e+\delta(C_j)`$. Thus (4) gives cost at most $`7e+\delta(C_j)`$ relative to $`D_j=C_j\wedge(W\vee T_0 C_j)`$. On masks $`D_j=(C_j\cap W)\cup C_{j+1}`$. Therefore

~~~math
 \rho(D_j\mid C_{j+1})\le
              s\big(|W\cap C_j|-|W\cap C_{j+1}|\big)+2e .
~~~

Finally, differences in a largest addition fiber on $`Z_j\times C_{j+1}`$ lie in $`4K\cap4C_{j+1}`$ on the first coordinate and determine the second. By (4) this intersection has log size at most $`r(Z_{j+1})+3e`$. Hence $`r(Z_j)\le r(Z_{j+1})+3e+\rho(Z_j\mid C_{j+1})`$, proving (8).

At the last step $`PZ_L\subseteq4W`$ and $`PZ_L\subseteq2C_L+2TC_L`$. Thus its cost relative to $`W\wedge(C_L\vee T_0 C_L)`$ is at most $`7e+\delta(C_L)`$ by the same calculation. Invertibility of $P$ gives

~~~math
      r(Z_L)\le s|W\cap C_L|+s|A|/L+8e+\delta(C_L).
~~~

Every mask expression used in the estimates fits the stated budget, including $`D_j\cup C_{j+1}`$ with at most $9L+2$ leaves. Sum (8), use (7) and (5), and note that
$`L(L+1)+\sum_{j=1}^L(2L+j)\le5L^2`$. We get $`Z\le sN+2s|A|/L+5L^2a+60L^2 e`$. Together with (6) and the pivot choice this proves (1).
