# A deterministic choice of the sites with larger Gaussian weights

## A lattice calculation in any order of the sites

The [varying weight estimate](a-varying-gaussian-weight-for-the-error-at-the-square.md) imposes every fitting shift along the way. Here we show that one can use just two weights, at the scale $t$ of the ordinary collision rate, if one allows a loss of some of the relations. The bound on the integral is exponentially small in $1/t$ in the logarithm per site.

Let $`M_*\subseteq\mathbb Z^n`$ be saturated of codimension $d$, $`D_*=(\mathrm{span}\,M_*)^\perp`$ and $`\Pi_*`$ the orthogonal projection to $`D_*`$. Assume $`0<t<1`$ and, for a fixed $B\ge1$,

~~~math
       \ln\det M_*-\tfrac12 d\ln(1/t)\le Bnt,\qquad
                 \|\Pi_*e_i\|^2\le Bt\qquad(1\le i\le n).             \tag{1}
~~~

Here and below use Euclidean covolume in the span, including determinant one for rank zero. We give the application of (1) to the collision comparison below. There is no requirement of a particular sequence of generators in the following theorem.

**Theorem.** Take $t$ sufficiently small in terms of $B$. Process the sites in **any prescribed order**. There is a deterministic choice of weights $`q_i\in\{1,Q\}`$, $`Q\asymp_B 1/t`$, and a saturated sublattice $`M\subseteq M_*`$ with

~~~math
        \mathrm{codim}\,M\le \#\{i:q_i=Q\}\ll_B nt .                 \tag{2}
~~~

Write $`D=(\mathrm{span}\,M)^\perp`$, $R=D\cap\mathbb Z^n$ and $`|y|_q^2=\sum_i q_i y_i^2`$. The construction gives

~~~math
           |y_i|^2\ll_B t |y|_q^2\qquad(y\in D,\ 1\le i\le n).        \tag{3}
~~~

For every fixed $\beta>0$ define

~~~math
    \phi_i(s)=
      \begin{cases}
       e^{-\beta\,\mathop{\mathrm{dist}}(s,\mathbb Z)^2},&q_i=1,
       \\ \sum_{l\in\mathbb Z}e^{-\beta Q(s-l)^2},&q_i=Q.
      \end{cases}
~~~

Then with matching Euclidean volume measures,

~~~math
       \boxed{\displaystyle
       \ln\frac{\int_{D/R}\prod_i\phi_i(y_i)\,dy}
                 {\int_D e^{-\beta|y|_q^2}\,dy}
                        \le C n e^{-c/t}.}                            \tag{4}
~~~

Here $C,c>0$ may depend on $B,\beta$. The same $M,q$ work for every $\beta$. The estimate controls the selected relations. It does not assert $`M=M_*`$.

## How the two weights are chosen

Relabel the sites in the prescribed order. Put $\sigma=3/2$, choose a sufficiently large constant $A$ in terms of $B$, and set

~~~math
             e^{2v}=At,\qquad Q=\sigma^2/(At)>1 .
~~~

For relations in width $r$ use the norm $`|l|_{1/q}^2=\sum_{i\le r}l_i^2/q_i`$. Write $`\det_{1/q}`$ for covolume in this metric and normalize the cost as

~~~math
      C_r(L)=\ln\det_{1/q} L+v(r-\mathop{\mathrm{rank}}\,L)
                                  +\tfrac12\sum_{i\le r}\ln q_i.
~~~

Start with $`M_0=0`$. At step $r$ try the large weight $Q$ on the new site and minimize this cost over

~~~math
          M_{r-1}\subseteq L\subseteq M_*\cap\mathbb Z^r .
~~~

Keep a greatest rank minimizer $`M_r`$, with any fixed deterministic rule for ties. The minimum exists by discreteness in each exterior power. Saturation is automatic since the target is saturated and enlarging to the saturation cannot increase cost. If no element of $`M_r`$ uses the new coordinate, keep the large weight. Otherwise change the weight there to one. In both cases retain the entire $`M_r`$ in every subsequent step.

With the **actual** weights $`M_r`$ is strictly optimal against its proper superlattices in the target in width $r$. This holds at the trial weights by the tie rule. Changing $Q$ to one can only increase the determinant of each orthogonal quotient by $`M_r`$, since the squared quotient norm is the minimum over lifts and the metric on the relation space increases. Thus strict optimality persists. At a site with large weight, the minimizer is exactly the preceding lattice, by this strict optimality at the preceding step.

Consider a site whose weight is changed to one. Put $`K=M_r\cap\mathbb Z^{r-1}`$ and choose a generator modulo $K$ whose last entry is positive. In the trial metric, projection off $K$ gives $(z,l)$ with last coordinate a positive integer $l$. Testing $K$ alone gives

~~~math
                |z|_{1/q}^2+l^2/Q\le e^{2v}.
~~~

Consequently $`l\le\sigma<2`$, so $l=1$ and $`|z|_{1/q}^2\le At`$. In the actual metric the quotient length is $`\sqrt{1+|z|_{1/q}^2}`$. By optimality at the preceding step $`C_{r-1}(K)\ge C_{r-1}(M_{r-1})`$. The new cost at its actual weight is therefore no smaller than the previous cost. At a site kept at the large weight the increase is exactly $v+\tfrac12\ln Q=\ln\sigma$. Writing $H$ for the number of such sites and $`M=M_n`$ gives

~~~math
                    H\ln\sigma\le C_n(M)\le C_n(M_*).                  \tag{5}
~~~

The last inequality follows by testing the target itself at the **final** step. In particular the count does not require equality of the two lattices.

Let $U$ have orthonormal columns spanning $`D_*`$. The complementary minor identity gives

~~~math
   C_n(M_*)=\ln\det M_*+vd+
             \tfrac12\ln\det(U^{\mathsf T}\mathrm{diag}(q)U).
~~~

Indeed in an orthonormal basis completed from the columns of $U$, Jacobi's identity for the complementary block of the inverse of $\mathrm{diag}(q)$ gives exactly this equality. By the trace bound on $\ln\det(I+X)$ for positive semidefinite $X$ and $`d=\sum_i\|\Pi_*e_i\|^2\le Bnt`$,

~~~math
       C_n(M_*)\le Bnt+\tfrac12 d\ln A+\tfrac12 Bt Q H .
~~~

Take $A$ large enough that $B\sigma^2/(2A)\le(\ln\sigma)/2$. This proves the count in (2). Every site of weight one increased rank by at least one, giving the codimension bound. For such a site the relation $(z,1)$ in the real span gives $`y_r=-\langle z,y_{<r}\rangle`$ on $D$. Weighted Cauchy–Schwarz gives (3) there and $`q_r=Q`$ gives (3) at the other sites.

## Controlling the normalized integral

Use the ratio in (4) at every intermediate step. A site kept at weight $Q$ is free when inserted. The integral of its summed factor over the circle equals the Gaussian integral over the line, so the ratio is unchanged.

At any other step first impose the additional old relations $`K/M_{r-1}`$. Use the weighted frequency metric $q$ and its dual relation metric $1/q$. Every rank-$`s`$ orthogonal quotient of $`K/M_{r-1}`$ for $s\ge1$ has determinant at most $e^{vs}\sigma$ in this dual metric. In fact if its kernel lifts to $L$ between $`M_{r-1}`$ and $K$, use $L$ as a trial omitting the new site in the minimization with $`q_r=Q`$. It saves $s+1$ ranks, and the last quotient length in $`M_r`$ is at least $1/\sqrt Q$. Hence

~~~math
                \det_{1/q}K/\det_{1/q}L\le e^{v(s+1)}\sqrt Q
                                                   =e^{vs}\sigma .
~~~

The dual of the orthogonal quotient $`K/M_{r-1}`$ therefore becomes weakly stable after scaling by $\sigma e^v$, that is, every sublattice has determinant at least one. To be explicit about the change of metric, scale frequencies by $`\mathrm{diag}(\sqrt{q_i})`$ and relations by its inverse. Then the projection of the old period lattice onto the orthogonal complement of the new frequency space inside the old one pairs integrally with the orthogonal quotient of the scaled relations. It is a sublattice of the indicated dual. By the [integral comparison (8)](a-varying-gaussian-weight-for-the-error-at-the-square.md#a-normalized-integral-and-the-cost-of-imposing-old-congruences) and the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice), the cost in the log ratio is at most

~~~math
                    O_{B,\beta}(\mathop{\mathrm{rank}}(K/M_{r-1}) e^{-c/t}).
~~~

The integral comparison applies for any fixed $\beta>0$, as its proof only uses cancellation of the common quadratic.

The new coordinate, imposed after $K$, is a linear form on the remaining frequency space with squared norm at most $At$ by the bound on $z$. The last entry one in the integral generator makes the new period lattice a graph over the preceding one. The same Jacobian appears in both integrals. Thus the [single-phase insertion estimate leading to (11)](a-varying-gaussian-weight-for-the-error-at-the-square.md#inserting-the-new-sites) costs at most $`O_{B,\beta}(e^{-c/t})`$ in the log ratio. It uses the tail of a Gaussian with density proportional to $e^{-\beta s^2/U}$ for $U\le At$, with zero cost for $U=0$. Summing proves (4), since the old rank increases sum to at most $n$.

## What is controlled for an arbitrary random frequency

Let $Y$ be any random vector in $[-1/2,1/2]^n$ pairing integrally with $`M_*`$. Put $`Z=\mathrm{proj}_{\mathrm{span}\, M}Y`$, the label of its integer pairings with $M$. This has finite range in $M^\vee$. For any $\beta>0$ and any random law, the same deterministic choice gives

~~~math
      \mathsf H(Z)\le
       \beta\mathbb E|Y|_q^2
       +(\ln2)\sum_{i:q_i=1}\Pr(|Y_i|\ge .49)+C n e^{-c/t}.           \tag{6}
~~~

To see this, use the [slice enlargement](a-varying-gaussian-weight-for-the-error-at-the-square.md#returning-to-the-binary-integral) with $\eta=1/500$. A Gaussian of density proportional to $`e^{-\beta|y|_q^2}`$ on $D$ has all coordinate variances $`O_{B,\beta}(t)`$ by (3). On displacements of sup norm at most $\eta$, the cutoff $`\rho(Y_i+\text{displacement})`$ in that proof is at least $1/2$ everywhere and equals one when $`|Y_i|<.49`$. Apply it only at the sites of weight one. For every possible label $z$, integrate $`e^{-\beta|y|_q^2}`$ with these cutoffs on $z+D$, dividing by the denominator of (4). The resulting mass $`m_z`$ satisfies

~~~math
          -\ln m_Z\le \beta|Y|_q^2
             +(\ln2)\sum_{i:q_i=1}\mathbf1_{\{|Y_i|\ge.49\}}
             +C n e^{-c/t}
~~~

by pairing opposite displacements and the Gaussian box estimate there. Unfolding all translates gives $`\sum_z m_z\le\exp(C n e^{-c/t})`$ by (4). Comparing the law of $Z$ with the normalized masses gives (6).

## Application to the terminal lattice at the square

In the [finite comparison](a-varying-gaussian-weight-for-the-error-at-the-square.md#the-finite-estimate) write $t=u/N$ and $L=\ln(1/t)$. Use the projected minimizers in that note at the lower threshold $`v_*=-L/2+C_*`$ and the upper threshold $3$, with $`C_*`$ a fixed positive constant. At their last simultaneous tie in width $n$ take the lower minimizer as $`M_*`$. This is the fitting lattice of a monic unit polynomial $F$ of degree $d$. We have $n\sim N$, $d\ll nt$ and

~~~math
                F_F(n)\le O(nt)+(L/2)d .
~~~

Here $`F_F(w)`$ is the log volume of the fitting shifts at width $w$. Indeed the trial at threshold $\ln\sqrt2$ contains the early fitting shifts and has log determinant at most $48u$ and nonnegative codimension. The changed threshold still gives log determinants $O(NtL)=o(N)$, using the bound $O(Nt)$ on the degree of the early polynomial, so saturation and the tie argument are unchanged.

Put $r=\lfloor n/4\rfloor$. By disjoint consecutive power bases,

~~~math
          F_F(r)\ge \tfrac12 d\ln\lfloor r/d\rfloor
                         \ge \tfrac12 d L-O(nt).
~~~

Consequently $`F_F(n)-F_F(r)\ll nt`$. The log volume increments are nonincreasing. Thus at $s=\lfloor n/2\rfloor$ the last increment is at most $`(F_F(n)-F_F(r))/(s-r)=O(t)`$. Each site is an endpoint of some interval of size $s$. Orthogonalizing the shift with coefficient one at the endpoint in this interval gives a vector of squared norm $1+O(t)$ including that endpoint. Thus the squared distance of the endpoint coordinate to the span of $`M_*`$ is $O(t)$, which verifies the second assertion of (1).

One may begin with an interval of $m$ sites all given weight $Q$ if $m=O(nt)$. Use the greatest rank minimizer at effective unweighted threshold $\ln\sigma$ inside the target on that interval. The initial ratio in (4) has logarithm $O(m e^{-c/t})$ by unfolding the summed factors and applying the weakly stable Gaussian estimate on the dual of the minimizing lattice, whose orthogonal quotients have determinants at most $\sigma$ per rank. The initial normalized cost is nonnegative, so the count proof adds at most $m$ sites to the bound. In particular one can start with the early fitting shifts by using a sufficiently small **fixed** positive threshold to obtain them, and taking their interval as the initial interval. They lie in the target when the same early shifts are used in defining the projected minimum.

Two issues remain for a full estimate at the scale $e^{-c/t}$. The selected lattice can omit some of the target relations, and the bound on the number of high weights alone does not bound their contribution in (6) for energies concentrated on a few sites.
