# An integer Schur test for the low Pisot coefficient

Let $A(X)=\sum_{j=0}^m a_j X^j$ be monic with $a_{m-1}=-m$, $a_0=m$, one root in $(m,m+1)$ and every other root strictly inside the unit circle. Put $n=a_1+1$ and $K=m^2-1$. The Schur algorithm gives rational predictions $\mu_j$ for the integers
```math
                 z_j=a_{j+1}-m a_{m-1-j},\qquad 1\le j\le m-1.
```
With $`b_j=z_j-\mathop{\mathrm{round}}(\mu_j)`$, choosing the smaller integer at a tie, the simultaneous bound is
```math
      \sum_{j=1}^{m-1}(z_j-\mu_j)^2\le (2n+n^2/K)^2,\qquad
      \sum_{j=1}^{m-1} b_j^2\le4(2n+n^2/K)^2.                      \tag{1}
```
In particular, if $`\|b\|_2\ge\eta m`$ along a sequence of rows, then $\liminf n/m\ge\eta/4$. It suffices to count any subset of the indices. The exact finite bound is $n\ge K(\sqrt{1+\eta m/(2K)}-1)$. The unrounded differences give limiting constant $\eta/2$ under the same norm hypothesis. A uniform such bound on the minimum over every polynomial in an unbounded set of degrees would imply the Salem gap. The required lower estimate for the norm is open. [Reduction to the low coefficient](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md)

## Computing the predictions

Use $`^*`$ for reversal in the actual degree and form $`P=A^*-mA`$. On the unit circle $`|mA|>|A^*|`$. Hence $P$ has $m-1$ zeros inside, counted with multiplicity, by Rouché. Its top coefficient in degree $m$ cancels. Thus $P$ has degree $h=m-1$, is strictly Schur stable, and its coefficients are
```math
             p_j=a_{m-j}-m a_j,\quad p_0=-K,\quad p_h=L=K+n .
```
The positivity $n\ge1$ also follows from the trace and norm estimate in the linked reduction. In particular $L>K$. Write $`f=P/P^*=\sum c_j X^j`$. This is a finite Blaschke product of degree $h$, with $c_0=-K/L$. For its real Schur parameters take $f_0=f$, $\gamma_i=f_i(0)$, and
```math
            f_i=\frac{\gamma_i+X f_{i+1}}{1+\gamma_i X f_{i+1}} .
```
For $i<h$ one has $|\gamma_i|<1$. Explicitly if $`f_i=V/V^*`$ with $V$ strictly stable and leading coefficient positive, then $`f_{i+1}=W/W^*`$ where $`W=(V-\gamma_i V^*)/X`$. The numerator before division has the same number of interior roots as $V$, and the division removes its root at zero. Its leading coefficient before division is the leading coefficient of $V$ times $1-\gamma_i^2>0$. This verifies each degree drop and shows that the last parameter is $\gamma_h=1$.

Given $\gamma_0,\ldots,\gamma_{j-1}$, let $t_j$ be the coefficient of $X^j$ obtained by setting $f_j=0$ in the displayed recursion. Any actual $f_j$ gives
```math
                  c_j=t_j+\gamma_j\prod_{i=0}^{j-1}(1-\gamma_i^2).
```
Indeed changing a tail by a constant at its first differing coefficient propagates that difference one degree higher with factor $1-\gamma_i^2$ at each preceding step. The Taylor coefficients through degree $j-1$ determine these earlier parameters by the inverse recursion.

Equating coefficients in $`P=P^*f`$ and isolating $p_{h-j}=z_j$ gives the explicit rational prediction and radius
```math
 \mu_j=\frac L K\left(Lt_j-p_j+
             \sum_{i=1}^{j-1}p_{h-i}c_{j-i}\right),\qquad
 R_j=\frac{L^2}{K}\prod_{i=0}^{j-1}(1-\gamma_i^2).
```
Then $z_j=\mu_j+R_j\gamma_j$, $R_1=2n+n^2/K$ and $R_{j+1}=R_j-(z_j-\mu_j)^2/R_j$. Since $R_{h+1}=0$, summation gives $\sum_{j=1}^h(z_j-\mu_j)^2/R_j=R_1$. The first inequality of (1) follows from $R_j\le R_1$. The rounded prediction is a nearest integer to $\mu_j$, so $|b_j|\le2|z_j-\mu_j|$, proving the second inequality. Everything is computed in rational arithmetic.

## Restrictions on the original coefficients

The first prediction alone gives
```math
 \left|a_2-m(a_{m-2}+n)-\frac{mn^2}{K}\right|\le 2n+n^2/K.
```
Here $p_1=-mn$ and $t_1=0$. More generally when $R_1<m/2$, the known low coefficient $a_{j+1}$ determines the opposite coefficient $a_{m-1-j}$ uniquely from the earlier coefficients, since only one integer congruent to $a_{j+1}$ modulo $m$ can lie in the interval of radius $R_j$. Thus the lower half determines the entire polynomial in that range.

For odd $m=2s+1$ fix $a_1$ and the quotients $\lfloor a_i/m\rfloor$ at $2\le i\le s$. There are at most
```math
                       \big[C(1+R_1/\sqrt{k})\big]^k,
                      \qquad k=s-1\ge1,                              \tag{2}
```
possible completions, for an absolute $C$. Decode the first $k$ integers $b_j$ successively. Their predictions are computable from the coefficients already recovered: $p_j$ uses $a_j,a_{m-j}$ and the $c_i$ with $i<j$ are known. Once $z_j$ is recovered, its residue modulo $m$ is that of $a_{j+1}$. The fixed quotient now gives $a_{j+1}$, and $a_{m-1-j}=(a_{j+1}-z_j)/m$. This recovers every coefficient. By (1) the code lies in the integer ball of radius $2R_1$. Cover its points by disjoint unit cubes and bound their total volume by that of the Euclidean ball of radius $2R_1+\sqrt{k}/2$, which proves (2). The same decoding gives an upper bound in even degree using one final step at the middle coefficient. For $n=O(m)$ and growing odd $m$, at most $(C'/\sqrt m)^k$ of the $m^k$ possible residue lists can occur at the fixed quotients.

## A degree-five example

Take $A=X^5-5X^4-3X^3-X^2+2X+5$. Here $n=3$, $K=24$, $L=27$. The Schur parameters of $`P/P^*`$ in order are
```math
                 -24/27,\ -23/51,\ 234/259,\ 8/29,\ 1.
```
These follow by successive steps $`V\mapsto(\mathop{\mathrm{lc}}(V)V-V(0)V^*)/X`$, allowing a positive scalar at each step. In reverse the strict inequalities on the first four parameters prove that all roots of $P$ lie in the disk. Indeed at each step the inverse numerator is a positive scalar times $`XW+\gamma_i W^*`$, and the first term dominates on the circle. Since $`(1-m^2)A=mP+XP^*`$, another application of Rouché puts four roots of $A$ inside. The signs $A(5)=-385$ and $A(6)=629$ locate its fifth root. At the first pair, $\mu_1=135/8$, $R_1=51/8$, $z_1=14$ and $b_1=-3$. In particular $(z_1-\mu_1)/R_1=-23/51$ agrees with the second Schur parameter.
