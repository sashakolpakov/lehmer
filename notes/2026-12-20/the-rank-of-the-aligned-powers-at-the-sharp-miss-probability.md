# The rank of the aligned powers at the sharp miss probability

## A necessary condition at the original prime

Use the [experiment with repeated tests](the-polynomial-for-a-large-probability-of-missing-the-windows.md#a-polynomial-at-the-same-prime). Thus $p$ has bit length $m$, the order of $x$ modulo $p$ is at least $m$, and we put

~~~math
     b\to\infty,\qquad r=b^{-1/2},\qquad j=\lceil m/b\rceil,
                 \qquad N=mr,\qquad l=\lfloor v/r\rfloor
~~~

with $b\le m$ and fixed $v>0$. Draw $j$ independent uniform length-$`b`$ windows on the cycle of $m$ positions and in each draw two independent uniform positions. Condition on equality modulo $p$ of the resulting two sums of powers of $x$. Let $c_l$ be the probability that $l$ fresh uniform points all miss the union.

**Theorem.** Suppose $c_l\to e^{-2v}$. Use the nontorsion algebraic unit $\beta$ supplied by the [polynomial theorem](the-polynomial-for-a-large-probability-of-missing-the-windows.md#a-polynomial-at-the-same-prime) at this same input, reducing to $x$ modulo $p$. There is a union $A\subset[0,m)$ of disjoint blocks of length $Lb$ with $L\to\infty$ and a subset $B\subset A$ such that

~~~math
       |A|\sim |B|\sim N,\qquad
       \boxed{\displaystyle
           \dim_{\mathbb Q}\mathop{\mathrm{span}}\{\beta^i:i\in B\}
                                      =o(j).}                         \tag{1}
~~~

Moreover every real linear functional $u$ on the real power coordinates satisfies

~~~math
        \max_{i\in B}|u(\beta^i)|^2
                       \ll r\sum_{i\in B}|u(\beta^i)|^2.              \tag{2}
~~~

The polynomial theorem gives degree $o(N)$. Here the comparison scale for the rank is $j\sim rN$. In particular, any interval of length equal to the degree contains only $o(j)$ sites of $B$, by independence of consecutive powers up to the degree.

## Fixing the blocks and their directions

Write $z_i$ for the character at $x^i$ or $\beta^i$ according to the group, with $0\le i<m$. Use

~~~math
     C_y=b^{-1}\sum_{i\in y+[0,b)}z_i,\qquad
     W_Y=m^{-1}\sum_{y\in Y}|C_y|^2,\qquad W=W_{[0,m)} .
~~~

At the prime put $D_j=\mathbb E_p W^j$ and use the probability $\nu$ of density $W^j/D_j$ relative to uniform frequency. By the [equality conditions for the miss bound](the-polynomial-for-a-large-probability-of-missing-the-windows.md#how-much-of-the-squared-mean-must-come-from-large-windows), in $\nu$-probability $W\sim r$ and the starts with $|C_y|\ge1-\delta$ carry a fraction $1-o(1)$ of its mass for each fixed $\delta>0$. Also $m$ eventually exceeds every fixed power of $b$.

Fix large $L$ and then small $\delta$. Partition into full blocks of length $Lb$, discarding the last incomplete block. Keep blocks with some start of modulus at least $1-\delta$ unless the sum of $|C_y|^2$ over starts of smaller modulus in that block exceeds $`\sqrt\delta\,b`$. With probability tending to one the discarded exceptions cost at most $`L\sqrt\delta\,mW`$ sites, since the total weight of the smaller starts is at most $\delta mW$.

By the [overlapping window estimate](translating-a-character-on-one-side-of-an-interval.md#sharp-cost-when-the-window-means-approach-one), all starts on kept blocks have modulus at least $1-\delta^{1/4}$. In fact the change is at most $2/b$ per step, so a drop of this size would spend too many steps below the threshold. Directions at starts at most $b/2$ apart differ by $O(\delta^{1/8})$ by averaging squared distances on their overlap. Rounding the first direction to a net of mesh $1/L$ gives one direction per block with mean squared distance of the sites to it at most $O(L^2\delta^{1/4}+L^{-2})$.

Let $A$ be the union of the kept blocks and $Y$ the starts whose windows lie wholly within one kept block. Take $L\to\infty$ slowly and $\delta$ sufficiently small for each $L$ by diagonalization. The high starts retained number at least $(1-o(1))N$ and all retained starts together number at most $mW/(1-\delta^{1/4})^2$. Dropping at most $b$ starts per block costs a fraction at most $1/L$. There are at most $(1+CL)^{m/(Lb)}=\exp(o(j))$ specifications of blocks and directions. Thus for one fixed specification, with $\omega_i$ the chosen directions, we have $|A|\sim |Y|\sim N$ and on a set of $\nu$-mass at least $\exp(-o(j))$,

~~~math
       W_Y\sim W\sim r,\qquad
       \sum_{i\in A}(1-\Re(\bar\omega_i z_i))=o(N).                   \tag{3}
~~~

## Moving the alignment to the unit

On the character torus of $\mathbb Z[\beta]$ write $D=\mathbb E_\beta W^j$, using Haar probability, and set $L_S=\sum_{i\in S}(1-\Re z_i)$ for any set $S$. We have

~~~math
          \mathbb E_\beta W_Y^j e^{-r L_A}
                         \ge e^{-o(j)} D_j\ge e^{-o(j)} D.           \tag{4}
~~~

Indeed (3) and $rN\sim j$ give this lower bound on the prime average with directions $\omega_i$. Remove the directions by the triangle inequality on Fourier coefficients. Use the [mixed integral comparison (4)](the-polynomial-for-a-large-probability-of-missing-the-windows.md#a-common-polynomial-and-the-mixed-integral) with one modification since the tests and the windows now overlap. In the negative Laplacian of $W_Y^j F$ for the test factor $F=e^{-r L_A}$ with independent extra site angles, the cross term combines with the squared gradient term. Dividing by $F$, we have for $j\ge2$

~~~math
   -j(j-1)W_Y^{j-2}|\nabla W_Y|^2
       -2j W_Y^{j-1}\nabla W_Y\cdot\nabla\ln F
    \le \frac{j}{j-1} W_Y^j|\nabla\ln F|^2 \le 2m W_Y^j .
~~~

The other terms cost at most $(2j+r|A|)W_Y^j$. Thus the conditional mean squared norm of the signed multiplicities is still $O(m)$. The projection count and maximality of the zero reading apply unchanged, giving (4).

Since $W_Y\le W$, (4) implies that for some $\epsilon_m\to0$ the event $`E=\{L_A\le\epsilon_m N\}`$ satisfies

~~~math
                 \int_E W_Y^j\ge e^{-o(j)}D.                          \tag{5}
~~~

Choose $\epsilon_m$ tending to zero slowly enough that the contribution of its complement, at most $e^{-r\epsilon_m N}D$, is negligible in (4).

## A comparison for Gaussian translations

Use the integral coordinates $a_i$ of $\beta^i$ in the power basis. For any $B\subseteq A$ with $s=|A\setminus B|$, let $P_B$ project orthogonally onto

~~~math
               V_B=\{(a_i^{\mathsf T}u)_{i\in B}:u\in\mathbb R^d\},
                 \qquad p_i=(P_B)_{ii}.
~~~

Here $d$ is the degree. For $\tau>0$ put $K=\sum_{i\in B}\min(1,\tau p_i)$. Translate by a Gaussian functional $u$ with density proportional to

~~~math
       \exp\left(-\frac{1}{2\tau}\sum_{i\in B}(a_i^{\mathsf T}u)^2
                                  -\frac{\gamma}{2}\|u\|^2\right),
                       \qquad \gamma>0 .
~~~

The phases are multiplied by $\exp(\mathrm i a_i^{\mathsf T}u)$, so the translations are in radians. The covariance on $B$ is bounded above by $\tau P_B$ and tends to it as $\gamma\downarrow0$, by singular value decomposition.

There are absolute constants $C,\eta>0$ such that whenever $s,K\le\eta N$,

~~~math
       \sup_\psi\Pr_u\{\psi-u\in E\}
               \ge \exp(-C r(s+K)-o(j)).                             \tag{6}
~~~

For a character $\chi$ in $E$ the Gaussian mean of $L_A(\chi+u)$ is at most $\epsilon_m N+2s+K$, since the attenuation at $i\in B$ is at least $e^{-\tau p_i/2}$. The elementary inequality

~~~math
              W_Y(\chi+u)\ge |Y|/m-2L_A(\chi+u)/m
~~~

uses $|z|^2\ge2\Re z-1$ and at most $b$ occurrences per site. As $W_Y(\chi)\le |Y|/m$, Jensen gives

~~~math
       \mathbb E_u W_Y(\chi+u)^j
          \ge W_Y(\chi)^j\exp(-C r(s+K)-o(j))
~~~

for $\eta$ small, using $j/|Y|\sim r$. Integrate on $E$ and use (5). Changing variables to $\psi=\chi+u$ bounds the integral above by $D$ times the supremum in (6).

## Bounding the sum of the truncated diagonals

Fix a sufficiently large absolute $M$ and put $\tau_0=1/(Mr)$. We claim that uniformly for $s\le\eta N$,

~~~math
             \sum_{i\in B}\min(1,\tau_0 p_i)\le s/2+o(N).              \tag{7}
~~~

Start with $\tau=\tau_0$, reducing it continuously if necessary so that $K\le\eta N$, with equality if reduced. For any fixed character $\psi$ tilt the Gaussian by $e^{-tL_B(\psi-u)}$ with $0\le t\le1/\tau$. For $i\in B$ choose a direction $w$ satisfying

~~~math
       a_i^{\mathsf T}w=1,\qquad
                    \sum_{k\in B}(a_k^{\mathsf T}w)^2=1/p_i .
~~~

This minimum is attained by the vector $P_B e_i/p_i$ of evaluations on $B$. Each $p_i$ is positive since $a_i\ne0$. The second derivative of the negative log density in that direction is at most $`2/(\tau p_i)+\gamma\|w\|^2`$. Take $\gamma$ small enough for this to be at most $3/(\tau p_i)$ at every $i$.

For clarity, if the second derivative is bounded above by $D_0$ and the mean cosine at this site is $q$, then

~~~math
                 q^2\le 2D_0(1-q),\qquad |q|\le 2D_0 .
~~~

Indeed the mean square log derivative is at most $D_0$ by integration by parts. Differentiate the sine once and use Cauchy–Schwarz. For the other bound differentiate the cosine twice. The density has second derivative bounded below by $-D_0$ times itself, with integral zero, so the integral of its absolute value is at most $2D_0$. This is the [one-site calculation](translating-a-character-on-one-side-of-an-interval.md#the-cost-of-each-earlier-site) in radians.

It follows by separating $q\le1/2$ and $q>1/2$ that $1-q\ge c\min(1,\tau p_i)$ for an absolute $c>0$. The derivative of the log normalizer is the negative sum of these deficits. Integration to $1/\tau$ gives

~~~math
       \Pr_u\{\psi-u\in E\}\le
       e^{\epsilon_m N/\tau}\mathbb E_u e^{-L_B(\psi-u)/\tau}
                   \le\exp((\epsilon_m N-cK)/\tau).
~~~

By (6) and $r\tau\le1/M$ this implies $cK\le C(s+K)/M+o(N)$. Choose $M$ large enough that $K\le s/2+o(N)$. This rules out $K=\eta N$, proving (7) at the original $\tau_0$.

## Removing positions and restoring their tests in reverse

Starting with $A$, remove one site at a time whenever its current diagonal is at least $5Mr$. Stop when there is no such site or when $\lfloor\eta N\rfloor$ sites have been removed. Write $B$ for the remaining set. Take the Gaussian for this $B$ at $\tau_0$. By (7) it qualifies for (6), with $K\le s/2+o(N)$.

For any $\psi$, insert the factors $`\exp(-Mr L_{\{i\}}(\psi-u))`$ for removed sites in **reverse** order. At insertion of $i$ let $S$ be the set just before its removal, and $p$ its diagonal then. All already inserted sites together with $B$ form $`S\setminus\{i\}`$. Use the minimizing direction for $S$ at $i$. At every partial coupling between zero and $Mr$ the second derivative of the negative log density is at most

~~~math
       Mr\sum_{k\in S}(a_k^{\mathsf T}w)^2+\gamma\|w\|^2
                        = Mr/p+\gamma\|w\|^2\le 1/4 .
~~~

Here we take $\gamma>0$ sufficiently small for all these finitely many directions, keeping the Gaussian nonsingular even when a deletion drops the rank. The cosine mean is at most $1/2$ by the second one-site inequality. Each insertion therefore multiplies the integral by at most $e^{-Mr/2}$. Since $L_{A\setminus B}\le L_A$, this proves

~~~math
        \sup_\psi\Pr_u\{\psi-u\in E\}
                           \le e^{Mr\epsilon_m N-Mrs/2}.
~~~

Comparison with (6) gives $Mrs/2\le(3C/2)rs+o(j)$. We chose $M$ arbitrarily large and fixed, so $s=o(N)$. Thus the process stopped with all diagonals below $5Mr$, proving (2). Finally (7) gives

~~~math
      \mathop{\mathrm{rank}}P_B=\sum_{i\in B}p_i
          \le 5Mr\sum_{i\in B}\min(1,\tau_0p_i)=o(rN)=o(j).
~~~

Integer coordinates give the same rank over the rationals. This proves (1).

The [Tauberian converse](poisson-deviations-for-the-covered-fraction-of-a-return.md#a-tauberian-converse-and-one-majority-test) would supply sequences attaining the assumed limit if uniform binary growth failed. The rank conclusion alone cannot exclude that case. In particular, for a fixed unit one can take the bit length so large that its entire degree is already negligible compared with $j$.
