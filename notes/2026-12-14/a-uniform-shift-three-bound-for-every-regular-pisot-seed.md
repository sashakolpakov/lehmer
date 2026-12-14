# A shift-three bound for every regular Pisot seed below two

Let $P$ be the monic minimal polynomial of any regular Pisot number $\theta\in(1,2)$, including the limit points in the classification of Amara and Talmoudi. Write $`P^*(X)=X^{\deg P}P(1/X)`$. **Every noncyclotomic irreducible factor of either $`X^3P+P^*`$ or $`X^3P-P^*`$ has a positive real root greater than $11/10$.** Its determinant ratio at every index is therefore greater than $121/100$. At shift three the regular families have two unbounded integer parameters. The proof reduces them to exact checks of 27 pairs of polynomials at shifts from zero through five. [Classification and defining polynomials, Panju, Theorem 6 and Table 1](https://cs.uwaterloo.ca/journals/JIS/VOL14/Panju/panju2.pdf#page=4) · [Determinant ratio bound](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [PARI/GP verifier](verify_regular_pisot_shift_three.gp)

## The sign and the seed size

Both hosts are monic units. Each has at most one strictly exterior root counting multiplicity, by applying Rouché on the circle to $`X^3P+s vP^*`$ and letting $v\uparrow1$ from below, for $`s\in\{-1,1\}`$. An integer factor missing the exterior root must be cyclotomic by Kronecker. Put $t=11/10$ and $q=189/100$. Every Pisot number exceeds $t$, since the smallest is the positive root of $X^3-X-1$. All the interior conjugates $u$ of $\theta$ satisfy $|u|\ge 1/\theta$, since $\prod|u|=1/\theta$ for these units. Thus $P(1/\theta)$ has sign $P(0)$, or vanishes. For $`s=-\mathop{\mathrm{sgn}}P(0)`$, the host at $\theta$ is nonpositive and has a real root at least $\theta$. It remains to check $`s=\mathop{\mathrm{sgn}}P(0)`$. [Smallest Pisot number and exterior-root argument](when-a-degree-generating-function-certifies-a-finite-cutoff.md#an-exact-cutoff-in-the-family-containing-lehmers-polynomial)

Put $h(a)=(1+ta)/(t+a)$. For $|u|=a<1$ we have $|(1-tu)/(t-u)|\le h(a)$ by maximizing the squared ratio at $\Re u=-a$. Also $h(a)h(b)\le h(ab)$ for $a,b\in[0,1]$. After clearing the positive denominators the difference is $t(t-1)(1-a)(1-b)(1-ab)$. Consequently

~~~math
 \left|\frac{P^*(t)}{P(t)}\right|
 \le\frac{t\theta-1}{\theta-t}\,\frac{\theta+t}{t\theta+1}.
~~~

Both factors decrease with $\theta>t$. At $\theta=q$ their product is strictly less than $t^3$, the difference being $1132771/243241000$. Since $P(t)<0$, every $\theta\ge q$ gives a negative host value at $t$ for both signs.

## The regular families and their cyclotomic factors

The defining polynomials are $H=X^m f+u g$, $u=\pm1$, $m\ge1$, together with the limit seeds $f$ themselves. The rows of Panju's table, with $r\ge1$, are

| $f$ | Choices of $g$ |
| --- | --- |
| $\Phi_r=X^r(X-2)+X-1$ | $X^r-X^{r-1}+1$, $X^r-X+1$, $(X^r+1)(X-1)$ |
| $\Psi_r=X^{r+1}-\sum_{i=0}^{r}X^i$ | $X^{r+1}-1$, $(X^r-1)/(X-1)$ |
| $\mathcal X=X^4-X^3-2X^2+1$ | $X^3+X^2-X-1$, $X^4-X^2+1$ |

At the circle point $Z$ put $U=Z^r$. In table order the three differences $|f|^2-|g|^2$ for $\Phi_r$ are $|1+U|^2|Z-1|^2$, the same expression again, and $|Z-U-1|^2$. For $\Psi_r$ they are $|(U-1)/(Z-1)|^2$ and $|ZU-1|^2$, with the continuous value at $Z=1$. For $\mathcal X$ they are $(y^2-3)^2$ and $(2-y)(y+2)^2$ at $y=Z+Z^{-1}$. Thus $|g|\le|f|$. Each $f$ is a Pisot minimal polynomial. Applying Rouché as before to $X^mf+u v g$ proves that $H$ has at most one exterior root. When $H$ supplies a Pisot seed, its other factors are cyclotomic after removing any power of $X$, since its leading coefficient is one and its normalized constant has absolute value one. The sole row with $g(0)=0$ is $\Phi_1$ with $g=X$. Removing $X$ gives the row $g=1$ at $m-1$. The finite check below includes $m=0$.

In particular if $H=PZ$ with monic cyclotomic product $Z$, then $`Z^*=Z(0)Z`$. In the sign $`s=\mathop{\mathrm{sgn}}H(0)`$, the shift-three host of $H$ is precisely $Z$ times the shift-three host of $P$ with sign $`\mathop{\mathrm{sgn}}P(0)`$. Multiplication of $H$ by $X-1$ also preserves this identity with the corresponding change of sign.

## Excluding the two infinite tails

For any normalized representation $H=X^M h+j$ used below, $h$ is monic, $M\ge1$, $\deg j\le k=\deg h$ and $j(0)\ne0$. Set $`s=\mathop{\mathrm{sgn}}j(0)`$ and $B=X^3h+sX^k j(1/X)$. Direct expansion gives

~~~math
              X^3H+sH^*=X^M B+sB^*.
~~~

There are two finite tests on $B$. When $B(t)<0$ and $`t^6(-B(t))>|B^*(t)|`$, every $M\ge6$ gives a real root greater than $t$. When $B=X^aD$ with $D$ a product of cyclotomic polynomials, $`B^*=\pm D`$ and the entire host factors into cyclotomic polynomials. These tests are performed on the following finite lists.

* For $\Phi_r$ with $r\le3$, $\Psi_r$ with $r\le2$, and $\mathcal X$, keep the original parameter $M=m$. In the normalized rows the polynomial is $`B=X^3 f+\mathop{\mathrm{sgn}}g(0) X^{\deg f}g(1/X)`$ for either $u$. After removing duplicates and the $g=X$ normalization there are 11 choices. Ten pass the strict evaluation test. The remaining pair $f=X^2-X-1$, $g=1$ gives $B=X^2(X-1)^2(X+1)$.
* For $\Phi_r$ with $r\ge4$ one has $-f(q)/q^r\ge2-q-(q-1)/q^4>1/25$ and $|g(q)|/q^r\le1+q^{-4}<27/25$. For $\Psi_r$ with $r\ge3$ one has $-f(q)/q^{r+1}\ge(2-q-q^{-4})/(q-1)>7/200$ and $|g(q)|/q^{r+1}\le1$. Since $q^6>45$, $m\ge6$ gives $H(q)<0$, so the seed exceeds $q$. The limit seeds in these ranges also exceed $q$.
* For $1\le m\le5$ in these large-$`r`$ rows, use $M=r-1$ for $\Phi_r$ and $M=r$ for $\Psi_r$. For $\Phi_r$, write $H=X^M h+j$ with $h=X^m X(X-2)+u a$ and $j=X^m(X-1)+u b$. The three pairs $(a,b)$ are $(X-1,1)$, $(X,1-X)$ and $(X(X-1),X-1)$. For $\Psi_r$, write $(X-1)H=X^M h+j$ with $h=X^m X(X-2)+u a$ and $j=X^m+u b$. The two pairs are $(X(X-1),1-X)$ and $(1,-1)$. Across the 50 choices of $m,u$ and row, 47 pass the strict evaluation test and the other three pass the cyclotomic test. This covers $M\ge6$.

The finite rectangle now contains $0\le m\le5$ with $1\le r\le6$ for $\Phi_r$, $1\le r\le5$ for $\Psi_r$, and both $\mathcal X$ rows. Factor the hosts for both $u$ and retain all monic noncyclotomic factors having a positive real root above one. Include the limit seeds from this rectangle. This deliberately tests a superset of the remaining seeds. There are 27 distinct row pairs and 200 distinct candidate seeds in the resulting check. Factoring their shift-three hosts with sign $`\mathop{\mathrm{sgn}}P(0)`$ yields 114 distinct noncyclotomic factors. Exact Sturm counts give a real root strictly above $11/10$ in all 114 cases. The verifier checks every finite certificate using integer or rational arithmetic.

This settles the regular-seed bound. Talmoudi's finiteness theorem and Boyd's effective enumeration imply there are only finitely many irregular Pisot numbers below $q$. Their possible outputs require a separate finite check for the particular bound $11/10$. [Boyd, *On beta expansions for Pisot numbers*, section 4](https://doi.org/10.1090/S0025-5718-96-00693-X)
