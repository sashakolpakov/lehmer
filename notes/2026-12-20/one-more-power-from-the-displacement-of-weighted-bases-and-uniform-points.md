# One more power from the displacement of weighted bases and uniform points

We give two estimates for adding one position. The first uses **arbitrary real labels on a random basis** of the columns. The second applies directly to distinct sums in a prime field, without requiring either a bound on the multiplicative order or a lift of the multiplier.

## Moving the total label of a basis

Let $v_i=C^iv_0$ span $\mathbb R^d$ for $0\le i<N$, with $|\det C|=1$. Define the zonotope $K_N=\sum_{i<N}[0,v_i]$ and $`Z_N=\mathop{\mathrm{vol}}_d K_N`$. For every integer $l\ge1$,

~~~math
 \boxed{\displaystyle
        \ln\frac{Z_{N+l}}{Z_N}
                     \ge \frac{\sqrt d}{2}\sum_{a=N}^{N+l-1}\frac1a.} \tag{1}
~~~

The [quadratic drift estimate (9)](one-more-binary-position-from-a-quadratic-drift-in-contracting-coordinates.md#keeping-all-roots-on-the-circle) gives the stronger dimension dependence $d^{2/3}$ for these orbits. The independent argument below also controls changes of the distribution of labels on general spanning lists.

For any spanning list with lengths $w_i>0$, its volume polynomial is

~~~math
           Z(w)=\sum_{|B|=d}|\det(v_i:i\in B)|\prod_{i\in B}w_i.
~~~

Indeed adding a segment increases volume by its length times the perpendicular projection volume, giving the formula by induction on dimension and list size. Sample a basis $B$ proportionally to its term. For real labels $a_i$ of range at most one, put $S_B=\sum_{i\in B}a_i$. Then

~~~math
                       \mathop{\mathrm{Var}}(S_B)\le d/4.
~~~

To see this, $Z(w)^{1/d}$ is concave in the lengths by Brunn–Minkowski. Substitute $w_i(1+t a_i)$ and differentiate twice at zero. The resulting inequality gives

~~~math
         \mathop{\mathrm{Var}}(S_B)
          \le \mathbb E\sum_{i\in B} a_i^2-\frac1d(\mathbb E S_B)^2,
~~~

which is $d$ times the variance of the label at a uniformly chosen member of the random basis.

Adjoin a nonzero column to a spanning list. Its inclusion probability at unit lengths is $p=1-Z_{\rm old}/Z_{\rm new}$. The conditional laws given inclusion and omission are unchanged by rescaling only the new column. Give it a length making the two events equiprobable. The variance just proved bounds the difference of their conditional means in absolute value by $\sqrt d$. Returning to unit lengths, the change in the unconditional mean is at most $p\sqrt d$.

In the list of $N+1$ positions use labels $i/N$. The two windows of $N$ positions have identical basis laws up to translation by one, since multiplication by $C$ preserves absolute determinants. Their mean total labels differ by $d/N$. Each window needs just one column to reach the common list. Consequently

~~~math
            \frac dN\le 2\sqrt d\left(1-\frac{Z_N}{Z_{N+1}}\right).
~~~

Use $1-e^{-x}\le x$ and sum over consecutive widths to get (1).

### A refinement for arbitrary real labels

Let $\mu_0,\mu_1$ be the two conditional basis laws given omission and inclusion of the new column. Use any positive lengths and real labels, without a bound on their range. Write

~~~math
         m_j=\mathbb E_{\mu_j} S_B,\qquad
         R_j=\mathbb E_{\mu_j}\sum_{i\in B}a_i^2
                       -m_j^2/d-\mathop{\mathrm{Var}}_{\mu_j}(S_B)
                      \qquad (j=0,1).
~~~

These two numbers $R_j$ are nonnegative and

~~~math
          \boxed{\displaystyle
             \sqrt{1-1/d}\,|m_1-m_0|\le \sqrt{R_0}+\sqrt{R_1}.}         \tag{2}
~~~

Thus when $d>1$ one can bound the change in the expected total label by the right hand side times $p/\sqrt{1-1/d}$, with $p$ the actual inclusion probability. This requires only the conditional first and second moments.

Indeed every mixture $(1-t)\mu_0+t\mu_1$ with $0<t<1$ is attainable by changing just one length. The differentiated concavity inequality above holds for arbitrary labels since it only uses infinitesimal perturbations of positive lengths. The excess of its right hand side over its left hand side at this mixture is

~~~math
                (1-t)R_0+tR_1-t(1-t)(1-1/d)(m_1-m_0)^2\ge0.
~~~

Pass to the endpoints to see $R_j\ge0$. Divide by $t(1-t)$ and take the infimum using $\inf_{0<t<1}(R_0/t+R_1/(1-t))=(\sqrt{R_0}+\sqrt{R_1})^2$. This proves (2).

For example, take two overlapping windows as in (1) and let $\pi_i$ denote the inclusion probability of position $i$ in the first window. With $a_0,\ldots,a_N$ arbitrary, the displacement to be bounded by summing the two changes is exactly

~~~math
                     \left|\sum_{i=0}^{N-1}\pi_i(a_{i+1}-a_i)\right|.
~~~

This follows by translation of the first basis law. Indicator labels measure how the expected number of chosen sites in any specified mask changes under a shift.

## A finite group bound without a return test

For any nonzero multiplier $x$ in a field and positive integers $Q,N$, put

~~~math
       Y_Q(N;x)=\#\left\{\sum_{i=0}^{N-1}a_i x^i:
                         a_i\in\{0,\ldots,Q\}\right\},
       \qquad \delta=\frac{Y_Q(N+1;x)}{Y_Q(N;x)}-1 .
~~~

Then

~~~math
                 2N\delta\ge 1-\frac{Y_Q(N;x)}{Y_{2Q}(N;x)}.           \tag{3}
~~~

In a prime field we also have

~~~math
             \boxed{\displaystyle
                  N\delta\ge\min\left(\frac14,\frac{1-Y_Q(N;x)/p}{2}\right).} \tag{4}
~~~

In particular $\delta\ge1/(4N)$ whenever $Y_Q(N;x)\le p/2$. This applies to binary digits through width $n-2$ at every $n$-bit prime, with no order restriction. The same lower bound holds at every width in characteristic zero.

Indeed let $A$ be the width-$`N`$ support and let $\mu$ be uniform on $A$. Each map $T_a(y)=xy+a$ for integers $0\le a\le Q$ sends $A$ injectively into the width-$`N+1`$ support, which contains $A$. Consequently $`\|\mu-(T_a)_*\mu\|_{\rm TV}\le\delta`$, where total variation is the supremum over events. The same bound applies to each inverse $U_a(y)=(y-a)/x$ by invariance of total variation under a common bijection. By the triangle inequality and contraction under pushforward, each composition of $t$ maps costs at most $t\delta$.

At length $N$ the compositions of the $U_a$ include $y\mapsto x^{-N}(y-u)$ for every $u\in A$. Comparing two of their image laws and multiplying by $x^N$ bounds the distance between $\mu$ and each translate by $w\in A-A$ by $2N\delta$. Hence

~~~math
                 |A\cap(A+w)|\ge(1-2N\delta)|A|
                               \qquad(w\in A-A).
~~~

Summing over $A-A$, a translate of the doubled digit support, proves (3). If $2N\delta<1/2$, every such intersection has size greater than $|A|/2$. Then $A-A$ is closed under addition, since for $w,z\in A-A$ the two subsets $A\cap(A+w)$ and $A\cap(A-z)$ intersect. It contains one, so in characteristic zero this is impossible. In a prime field it equals the entire field, and summing the overlap bound gives $|A|\ge(1-2N\delta)p$. This proves (4).
