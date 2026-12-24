# Neutral width at the binary capacity

## A bound for all directions

Use the [common scalar families (17)](one-scalar-for-every-length-with-nearly-linear-padding.md#counting-the-common-multipliers-at-the-original-prime) at an odd prime $p$, with $`n=\lceil\log_2p\rceil`$, $x$ of order at least $n$, $2\le r\le n$, $2\le w\le\lceil\sqrt n\rceil$, $m=n-w$ and $L\ge1$ integral. Suppose the family is nonempty and $n$ is sufficiently large. Use the shortest progression, of length $t=\lfloor n/r\rfloor$, dividing by $x^{r-1}$ before [lifting](one-scalar-for-every-length-with-nearly-linear-padding.md#lifting-from-the-first-progression). Write $\alpha$ for the lifted unit, $\beta=\alpha^r$, $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\ln M(\alpha)$, $I=[\mathbb Z[\alpha]:\mathbb Z[\beta]]$ and $C$ for the set of lifted scalars after this division.

With $U$ as below there is one $y$ such that

~~~math
      U=\left\{\sum_{c\in C}a_c c:a_c\in\mathbb Z,
                                      \ \sum_c|a_c|\le L\right\},
      \qquad y+\sum_{i\lt m}\alpha^i U\subseteq A_t(\beta).               \tag{1}
~~~

Here $`A_j(z)`$ is the binary sumset of $1,z,\ldots,z^{j-1}$. Indeed lift a chosen output at each integer table of coefficients allowed in (17). A unit step in a coefficient gives a difference of outputs. All steps in that coordinate have the same difference by the norm comparison, and the differences at successive sites for a given scalar differ by multiplication by $\alpha$. The admissible tables are connected by these steps through zero. This proves (1), even when different choices have the same residue. Also $`|A_m(\alpha)|=|A_m(x)|`$, $d\le n$ and each scalar belongs to the conductor by the same lifting argument.

Let $f$ be any real linear functional on the real embedding space of the field. Put

~~~math
     B_i(f)=\max_{c\in C}|f(c\alpha^i)|,\qquad
     V(f)=\sum_{j\lt t} f(\beta^j)^2,\qquad
     y_0=y-\tfrac12\sum_{j\lt t}\beta^j .
~~~

**Theorem.** For every $f$,

~~~math
 \boxed{\begin{aligned}
   |f(y_0)|+\left(1-\frac1w\right)L\sum_{i\lt m} B_i(f)
       +\frac1w\sum_{i\lt m}\ln\sum_{u\in U}e^{f(\alpha^i u)}
      &\le\sum_{j\lt t}\ln\left(2\cosh\frac{f(\beta^j)}2\right).
 \end{aligned}}                                                      \tag{2}
~~~

The maximum is taken separately at each site. In particular this controls any real linear combination of the real and imaginary parts of the neutral embeddings, with no separation condition on their angles.

Write

~~~math
       E_*=t\ln2-\frac mw\ln|U|,\qquad
       E_1=t\ln2-\ln|A_m(x)|,\qquad
       E_r=t\ln2-\ln|A_{\lfloor m/r\rfloor}(\beta)|.
~~~

All three are nonnegative, with $`E_r\le E_1+\lceil w/r\rceil\ln2`$. We will obtain

~~~math
 \begin{aligned}
   |f(y_0)|+(1-1/w)L\sum_{i\lt m}B_i(f)
                &\le\sqrt{E_*V(f)/2},
   \\ |f(y_0)|+(1-1/r)L\sum_{i\lt m}B_i(f)
                &\le\sqrt{E_r V(f)/2},
   \\ |f(y_0)|+\frac L2\sum_{i\lt m}|f(c\alpha^i)|
                &\le\sqrt{E_1 V(f)/2}\qquad(c\in C).
 \end{aligned}                                                        \tag{3}
~~~

The same conclusions work directly in characteristic zero under (1) with $d\le n$, replacing $`A_m(x)`$ by $`A_m(\alpha)`$.

## Free choices every $w$ positions

For each $`0\le a<w`$ take $`J_a=\{i\in[0,m):i\equiv a\bmod w\}`$. We claim that

~~~math
          (u_i)_{i\in J_a}\longmapsto \sum_{i\in J_a}\alpha^i u_i
             \quad\text{is injective on }U^{J_a}.                    \tag{4}
~~~

For an embedding $\sigma$ put $`R=|\sigma\alpha|`$ and $`S_b(R)=\sum_{j<b}R^j`$. Since $U$ is symmetric, every $u\in U$ gives a copy of the list of segments with endpoints $\pm u\alpha^i$ inside the convex hull of the outputs, after translation and Minkowski addition. Comparing widths in each direction and integrating in the complex plane gives

~~~math
    |\sigma(u-u')|
       \le B(R):=\frac{S_{rt}(R)}{S_m(R)S_r(R)}
       \le \frac{n}{m}\frac{\max(1,R)^w}{S_r(R)}
                                  \qquad(u,u'\in U).                 \tag{5}
~~~

The second inequality follows by comparing averages of decreasing geometric lists, using reversed lists if $R>1$.

If two different words have the same reading, let $v$ be their first nonzero digit difference and divide by the corresponding power. For $`R<1`$ the rest of the word yields the further estimate $`|\sigma v|\le B(R)R^w/(1-R^w)`$. Thus in the product of (5) we gain a factor $\min(1,R^w/(1-R^w))$ at each contracting embedding. The product of the expanding factors $\max(1,R)^w$ cancels the product of $R^w$ on contracting embeddings by the unit norm. The remaining cost at each contracting embedding is

~~~math
        \min(R^{-w},1/(1-R^w))\le2 .
~~~

Also $`\prod_\sigma S_r(R)\ge r^d`$ by the arithmetic-geometric mean inequality. Hence $`|N(v)|\le (2n/(mr))^d<1`$ for $r\ge3$, impossible for a nonzero algebraic integer.

For $r=2$ keep the sharper estimate $`S_{rt}(R)/S_m(R)\le(1-(2/3)^{m/w})^{-1}`$ at contracting embeddings with $R^w\le2/3$. Over all these embeddings the product of those ratios is at most $1+o(1)$ since $d\le n$ and $m/w\gg\sqrt n$. Their remaining costs are at most two each. Every other embedding costs at most $3n/(2m)$ including its ratio, since $`R^{-w}<3/2`$ for the remaining contracting embeddings. At least one embedding is expanding. After division by $2^d$ this gives $`|N(v)|\le(1+o(1))3n/(4m)<1`$, proving (4).

In the prime setting (4) holds also for the reduced readings, identifying the digits with their reductions. Indeed two of these sums occur with the same center in (1). If they agree modulo $p$, the corresponding binary outputs agree over the unit by the norm comparison for powers through exponent $n$. In particular the digits themselves reduce injectively.

## Summing weights on the free positions

Fix $a$ and maximize $`f(\alpha^i u_i)`$ at all sites outside $`J_a`$. Its maximum equals $`L B_i(f)`$. Vary the remaining digits over $U$ independently. By (4) the resulting sums in (1) are distinct. Subtract $`\tfrac12\sum_{j<t}\beta^j`$ from the outputs and sum the exponential of $f$ on these points. They use at most the total weight of all binary output words, including multiplicities. Taking logarithms gives

~~~math
     f(y_0)+L\sum_{i\notin J_a} B_i(f)
          +\sum_{i\in J_a}\ln\sum_{u\in U}e^{f(\alpha^i u)}
        \le\sum_{j\lt t}\ln\left(2\cosh\frac{f(\beta^j)}{2}\right),
~~~

where the first sum over $i$ uses $`0\le i<m`$. Apply the same inequality to $-f$ and use the symmetry of $U$ to replace $`f(y_0)`$ by $`|f(y_0)|`$. Averaging over $a$ proves (2).

Each log digit sum is at least $`\ln|U|`$ by symmetry. For the second line of (3), write $`a_0=\lfloor m/r\rfloor`$ and fix any $`c_0\in C`$. In (1) use zero or $`c_0`$ at every site to obtain $`|A_t(\beta)|\ge |A_m(\alpha)|`$. Dropping the final $`t-a_0\le\lceil w/r\rceil`$ output bits proves the claimed upper bound for $`E_r`$.

Now take each residue class modulo $r$ in $[0,m)$ in turn. Maximize at all sites outside this class. Within the class allow $`\pm Lc_0`$ independently. The distinct contributions from this class form a centrally symmetric set of at least $`|A_{a_0}(\beta)|`$ points, since the first $`a_0`$ such positions give a translate of a nonzero multiple of $`A_{a_0}(\beta)`$. Their average under $f$ is zero. Thus their total exponential weight is at least $`|A_{a_0}(\beta)|`$ by Jensen's inequality. Taking both signs of $f$ and averaging the log bounds over the $r$ classes gives the second drift term with additive log count $`\ln|A_{a_0}(\beta)|`$. This retains the independent maxima even for $L=1$.

For the third line of (3), fix $c$ and let each site use zero or $L c$ with sign chosen at that site to make its contribution nonnegative under $f$. This oriented binary set is a translate of $`Lc A_m(\alpha)`$. Its **distinct** points are centrally symmetric about half the sum of the chosen steps, so their average under $f$, after restoring the center $`y_0`$, is $`f(y_0)+(L/2)\sum_i|f(c\alpha^i)|`$. Jensen's inequality on these points gives the analogous log weight bound with additive term $`\ln|A_m(\alpha)|`$. Again both signs of $f$ are available.

Taking $f=0$ gives nonnegativity of all three deficits. For a general $f$ apply these bounds to $u f$ for $u>0$, using $\ln\cosh z\le z^2/2$. Each left side of (3) is bounded by $E/u+u V(f)/8$ with the corresponding deficit $E$. Infimizing in $u$ proves (3).

## A penalty for each neutral conjugate

Write $`d_0=\#\{\sigma:|\sigma\alpha|=1\}`$. Put

~~~math
   \Delta=\frac1t\min\left(E_1,\frac{E_*}{4(1-1/w)^2},\frac{E_r}{4(1-1/r)^2}\right),\qquad
   J(R)=\frac{t S_t(R^{2r})}{S_t(R^r)^2},\qquad
   \zeta(R)=\min(1,\pi\sqrt{\Delta J(R)}).
~~~

At every embedding,

~~~math
              |\sigma c|\le \frac{B(R)}{2L}\zeta(R)
                                             \qquad(c\in C).         \tag{6}
~~~

Indeed the factor one follows by taking digits $\pm Lc$ in (5). Apply (3) to $f(z)=\Re(e^{\mathrm i\phi}\sigma z)$ and average over $\phi$. Each absolute projection averages to $2/\pi$ times its modulus. By Cauchy–Schwarz the average of $\sqrt{V(f)}$ is at most $`\sqrt{S_t(R^{2r})/2}`$. Substitution gives (6). In particular $\Delta>0$.

The lifting argument gives $\mathbb Q(\beta)=\mathbb Q(\alpha)$. Each nonzero difference of points of $`C\cup\{0\}`$ therefore has absolute norm at least $I^2$ by the conductor formula. Scale each embedding by the reciprocal of its radius in (6). The points are in the unit ball of the maximum modulus norm on the real embedding space. Their mutual distances are at least $`(I^2/\prod_\sigma(B(R)\zeta(R)/(2L)))^{1/d}`$ by the norm bound. This lower bound on distance is at most one by comparison to zero. Packing balls of half that radius as in the [scalar bound (20)](one-scalar-for-every-length-with-nearly-linear-padding.md#packing-the-lifted-multipliers) gives

~~~math
 \boxed{\displaystyle
   \ln(1+|C|)\le wH+d\ln(n/m)-d\ln(2rL/3)-2\ln I+
                                   \sum_\sigma\ln\zeta(|\sigma\alpha|).}   \tag{7}
~~~

Here we used the last inequality of (5) and $`\prod_\sigma S_r(R)\ge r^d`$. Every neutral embedding has $J(1)=1$. Other embeddings also give a gain when $\Delta J(R)$ is small.

For example, fix $r$ and suppose along some sequence of these families that $rH\to\ln2$. Then

~~~math
              0<\Delta\le \ln2-rH+O_r((1+w)/n)\longrightarrow0 .
~~~

Indeed the lifting proof gives $`nH\le\ln|A_n(x)|+O(1+w/r)`$ and $`\ln|A_m(x)|\ge\ln|A_n(x)|-w\ln2`$. Thus (7) costs at least $`\frac12 d_0\ln(1/(\pi^2\Delta))`$ beyond the bound without the last sum. If a positive fraction of the conjugates are neutral, **no such family exists with $w=O(d)$**. The penalty forces $w/d\to\infty$. This still leaves sources whose stride entropy stays away from binary capacity.
