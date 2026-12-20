# Ranks modulo every prime for translates of a minimum volume lattice

## A finite sufficient condition for a positive endpoint sum

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with no quotient of distinct conjugates a root of unity. Write

~~~math
 h_i=\ln|\sigma_i\alpha|,\qquad H=\sum_i h_i^+,\qquad
 R=\frac{4H^2}{\sum_i h_i^2},\qquad b=\max_i |h_i|.
~~~

Both embeddings of each complex pair count. Thus $2\le R\le d$. The [one-root endpoint sum (5)](a-tauberian-estimate-for-deleting-one-root-at-a-time.md#one-finite-endpoint-inequality-for-the-powers-in-a-prime-cycle) is bounded below by $1-e^{-2H}$ at every admissible width by (3) there.

Let $\Lambda$ be any full lattice in $\mathbb Q(\alpha)$ preserved by multiplication by $\alpha$, for example $\mathbb Z[\alpha]$. Take any positive weights $w_i$ equal on conjugate pairs and use the Euclidean norm

~~~math
                  \|x\|^2=\sum_i w_i|\sigma_i x|^2 .
~~~

For a scale $a>0$ and a sublattice $M\subseteq\Lambda$ of rank $k$ define

~~~math
  f(M)=\ln(\det M/a^k),\qquad
  \delta(M)=f(M)-\min_{L\subseteq\Lambda} f(L).
~~~

Determinants are covolumes in the span, and the zero lattice has determinant one. The minimum includes ranks zero and $d$. It exists by discreteness in each exterior power and is a finite test for algebraic weights and scale. Indeed one need only enumerate integral exterior vectors with norm at most $a^k$ at rank $k$, retaining primitive decomposable ones.

For any nonempty finite $S\subseteq\mathbb Z$ write

~~~math
 \begin{aligned}
    s&=|S|,\qquad \bar j=s^{-1}\sum_{j\in S} j,\qquad
             \theta=\bar j-\lfloor\bar j\rfloor,
 \\ Q(S)&=\sum_{j\in S}(j-\bar j)^2+s\theta(1-\theta),
 \\ L_S&=\sum_{j\in S}\alpha^j M,\qquad
             I_S=[\Lambda\cap\mathbb Q L_S:L_S].
 \end{aligned}
~~~

**Theorem.** For $0<k<d$ we have

~~~math
 \boxed{\displaystyle
      \ln I_S\ \le\ s\delta(M)
                + Q(S)\min\left(\frac{2H^2}{R},\, k b^2,\,(d-k)b^2\right).}       \tag{1}
~~~

In particular, put bases of the translates side by side in any integral basis of $\Lambda$. If the column rank drops by $u$ on reduction modulo **any** prime $p$, then

~~~math
 \boxed{\displaystyle
      H^2\ge\frac{R}{2Q(S)}\big(u\ln p-s\delta(M)\big) }                 \tag{2}
~~~

for $s\ge2$. Indeed $p^u\mid I_S$ by integer diagonal reduction. One may sum $u\ln p$ over different primes. For a test free of any radial information use $R\ge2$.

For example, suppose $M$ minimizes $f$ and $`S=\{0,\ldots,s-1\}`$. Then $Q(S)=s(s^2-1)/12$ for odd $s$ and $s(s^2+2)/12$ for even $s$. Thus even a single rank loss implies a uniform positive endpoint sum whenever $s^3=O(R)$. A loss proportional to $s$ suffices throughout $s^2=O(R)$. These implications remain valid for near minimizers with $s\delta(M)\le u(\ln p)/2$. For $s=2$ a sharper estimate below gives $`H\ge \tfrac12\mathop{\mathrm{arcosh}}(p^{2u})`$ at an exact minimizer.

The tests do not require calculating the rational rank when a simpler lower bound works. On any progression of length $s$ with nonzero step the rank is at least $\min(d,k+s-1)$. Indeed multiplication by the step power has no nonzero proper rational invariant subspace, since the conjugates of that power are distinct. Each additional translate therefore increases the rank until the full space is reached. For example, confinement modulo $p$ to an invariant subspace of dimension below this lower bound suffices.

## Cancelling the linear change in log volume

Let $U$ have orthonormal columns spanning the image of $M$ under $x\mapsto(\sqrt{w_i}\sigma_i x)_i$, complexified. Put $`D=\mathop{\mathrm{diag}}(h_i)`$ and

~~~math
 g(t)=\tfrac12\ln\det(U^* e^{2tD} U),\qquad
 P_t=e^{tD}U(U^*e^{2tD}U)^{-1}U^*e^{tD}.
~~~

Here $P_t$ is an orthogonal projection of rank $k$. For integral $j$ we have $g(j)=f(\alpha^j M)-f(M)$ since the phases of the embeddings act unitarily. Differentiation gives

~~~math
 \begin{aligned}
    g'(t)&=\mathop{\mathrm{tr}}(P_tD),
 \\ g''(t)&=2\mathop{\mathrm{tr}}(P_tD(I-P_t)D)
          =2\sum_{i\lt l}|(P_t)_{il}|^2(h_i-h_l)^2 .
 \end{aligned}                                                          \tag{3}
~~~

For the first expression for $g''$ use $P_t'=DP_t+P_tD-2P_tDP_t$. For the second use $P_t^2=P_t$. Each row has off-diagonal squared sum $`(P_t)_{ii}(1-(P_t)_{ii})\le1/4`$. Bounding $`(h_i-h_l)^2`$ by $2(h_i^2+h_l^2)$ gives $g''(t)\le\sum_i h_i^2$. Also $g''(t)/2$ is the squared Frobenius norm of $`(I-P_t)DP_t`$, at most $\min(k,d-k)b^2$. Thus for all real $t$,

~~~math
       g(t)\le t g'(0)+t^2\min(2H^2/R,kb^2,(d-k)b^2).
~~~

For two sublattices $A,B$, orthogonal projection off the common span of $A\cap B$ gives

~~~math
     \delta(A+B)+\delta(A\cap B)\le\delta(A)+\delta(B).                \tag{4}
~~~

Indeed in that span let $A_0,B_0$ be the restrictions. Then the restriction of $A+B$ is $A_0+B_0$ and
$\det(A_0+B_0)\det(A_0\cap B_0)=\det A_0\det B_0$. Off the common span the volume of the union of the two projected bases is at most the product of their volumes. Ranks add in the same identity.

The index $I_S$ is unchanged by translating every exponent by any integer, since multiplication by $\alpha$ is unimodular. For every integer $c$ use (4) repeatedly and $\delta\ge0$ to get

~~~math
       \ln I_S\le\delta(L_{S-c})\le s\delta(M)+\sum_{j\in S}g(j-c).
~~~

The first inequality holds since saturation reduces $f$ by $\ln I_S$. Choose $c$ randomly between the two adjacent integers about $\bar j$ with mean $\bar j$. After expectation the linear terms vanish and the sum of expected squares is exactly $Q(S)$. This proves (1).

## Two translates and a gap in the volume profile

For a nonzero integer $q$ let $A=M$, $B_\pm=\alpha^{\pm q} M$ and $`r=\mathop{\mathrm{rank}}(A+B_+)-k`$. The ranks of the two sums agree since one is a translate of the other. Write $\Gamma_\pm$ for the negative log of the product of the sines of the principal angles between $A$ and $B_\pm$ after removing the common span. This is precisely the loss in the projected volume calculation in (4), so $\Gamma_\pm\ge0$. Write $\mathbb E_\pm$ for the average over these signs, $\Gamma=\mathbb E_\pm\Gamma_\pm$ and $L^{\rm sat}=\Lambda\cap\mathbb Q L$. We obtain

~~~math
 \boxed{\begin{aligned}
    &\ln I_{\{0,q\}}+\Gamma+\mathbb E_\pm\big[\delta((A+B_\pm)^{\rm sat})+\delta(A\cap B_\pm)\big]
       -2\delta(M)
       \\ &\hspace{2em}\le
         \min\left(\frac{2q^2 H^2}{R},
                        \ \tfrac12\ln\cosh(2qH)\right).
 \end{aligned}}                                                        \tag{5}
~~~

Indeed, applying (4) with its exact angle correction and averaging over both signs, the left side equals $(g(q)+g(-q))/2$. Only the index is used unchanged under translation. The angle and volume terms are averaged because the metric may change on translating.

For the first bound apply (3). For the second use Cauchy–Binet to write $e^{2g(q)}=\mathbb E e^{2qX}$ where $X$ is a sum of $k$ of the $h_i$ with probabilities the squared absolute minors of $U$. Since $-H\le X\le H$, linear interpolation at the endpoints gives

~~~math
      \mathbb E e^{\pm2qX}
           \le \cosh(2qH)\pm (\mathbb E X/H)\sinh(2qH).
~~~

Multiply the two inequalities and take logs.

For an application independent of reduction modulo primes, let $c_j$ be the minimum of $\ln\det L$ at rank $j$. Suppose the lower convex envelope of these points has an interior vertex at $k$, with a slope increase $\lambda>0$. Choose $M$ attaining $c_k$ and $\ln a$ midway between the two slopes. Then $\delta(M)=0$ and $`\delta(L)\ge \lambda|\mathop{\mathrm{rank}} L-k|/2`$. Hence (5) implies

~~~math
          H^2\ge \frac{R}{2q^2}
                  \big(r\lambda+\ln I_{\{0,q\}}+\Gamma\big).          \tag{6}
~~~

Here $r\ge1$ by the hypothesis on quotients. In particular even a slope increase of order $1/R$ suffices at $q=1$. On any sequence with $H\to0$ every such vertex has $r\lambda=o(1/R)$, every two adjacent translates of the minimizing lattice have saturated sum, and the sum of squared cosines of their nontrivial principal angles is $o(1/R)$ by $-\ln\sin t\ge\cos^2(t)/2$.

## A test with one arbitrary sublattice

No minimization or rank computation modulo a prime is needed for the following consequence. For **every** rank-$`k`$ sublattice $M$ with $0<k<d$,

~~~math
     \boxed{\displaystyle
       H^2\ge \frac{R}{d-k}\ln
                \frac{(\det\Lambda)^{1/d}}{(\det M)^{1/k}} .}          \tag{7}
~~~

Indeed let $C(j)$ be the lower convex envelope above. Its second difference at each interior integer is either zero or the slope increase there, at most $2H^2/R$ by (6) with $q=1$. Hence $C(j)+(H^2/R)j(d-j)$ is concave. Comparing with the chord between $C(0)=0$ and $C(d)=\ln\det\Lambda$ gives (7) since $\ln\det M\ge C(k)$.

For example, if $R\gg d$ then a fixed multiplicative saving in covolume per dimension at **any** rank implies a uniform positive endpoint sum. Even without a hypothesis on $R$, a saving at a fixed codimension suffices by $R\ge2$.

The conditions above are sufficient. There need not be an interior vertex in a given metric. The argument leaves open whether a suitable choice of lattice, weights and translates always gives a positive uniform bound.
