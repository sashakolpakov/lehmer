# The determinant of a pair of cyclic modules

## The height left after subtracting two single determinants

Let $T$ be an invertible linear operator on a rational vector space $V$ of dimension $D$. Suppose $u,v$ generate $V$ as a module over $`\mathbb Q[X]`$, with $X$ acting by $T$. Assume the invariant factors are monic integer polynomials $g\mid f$, so

~~~math
       V\simeq \mathbb Q[X]/(f)\oplus\mathbb Q[X]/(g),
             \qquad D=\deg f+\deg g .
~~~

Allow $g=1$. Fix an integer $w\ge D$ with $w\ge1$. Use the Euclidean norm of the coefficient vector on polynomials of degree below $w$. For a monic integer polynomial $F$ of degree at most $w$, let $`V_w(F)`$ be the log covolume in their span of the integral multiples of $F$ fitting in this width. The shifts $X^iF$ for $`0\le i<w-\deg F`$ are a lattice basis by monic division. A zero lattice has covolume one.

Let $`\mathcal D_w`$ be the log covolume in its span of the relation lattice

~~~math
          \{(a,b)\in\mathbb Z[X]_{\lt w}^2:
                        a(T)u+b(T)v=0\},
~~~

using the orthogonal sum of the two coefficient spaces. Put $R=f/g$. For each distinct monic irreducible $P\mid R$, write $`e_P=\mathop{\mathrm{ord}}_P R`$, $`d_P=\deg P`$ and $`K_P=\mathbb Q[X]/(P)`$. Take the images of $u,v$ under

~~~math
        V\longrightarrow g(T)V/P(T)g(T)V,\qquad
                        z\longmapsto g(T)z\bmod P(T)g(T)V .
~~~

The target is one-dimensional over $`K_P`$, since $g(T)V$ is cyclic with annihilator $R$. If the image of $u$ is nonzero, let $`\gamma_P\in K_P`$ be the ratio of the image of $v$ to that of $u$. When $P\mid f$ and $P\nmid g$, this is the ratio of the two generators on the cyclic $P$-primary component after reduction modulo $P$. In fact multiplication by $g$ is invertible there.

**Lemma.** With $h$ the absolute logarithmic Weil height,

~~~math
       \boxed{\displaystyle
         \mathcal D_w-V_w(f)-V_w(g)
                \ \ge\ \sum_P e_P d_P h(\gamma_P).}                  \tag{1}
~~~

The sum uses all distinct factors with the indicated ratio defined, and $h(0)=0$. The weight $`e_P`$ is the difference between the two multiplicities in $f,g$. The degree factor is $`d_P`$ even when the ratio generates a proper subfield of $`K_P`$.

## The exact determinant quotient

In $`V/g(T)V\simeq(\mathbb Q[X]/(g))^2`$, the images of $u,v$ form a basis over $`\mathbb Q[X]/(g)`$ if $g\ne1$. Indeed they induce a surjection of rational vector spaces of equal dimension from the free module of rank two over this ring. Thus any relation has both coefficient polynomials divisible by $g$. This also holds trivially if $g=1$. If $R=1$ these are all the relations and (1) is equality with empty sum. Assume $`\deg R>0`$ below.

Write $U$ for the real space of fitting multiples of $g$ with the inherited coefficient metric, and $\Gamma$ for its integral lattice. In the real algebra $`\mathcal R=\mathbb R[X]/(R)`$ use the Euclidean metric on the power basis. Define

~~~math
          E:U\to\mathcal R,\qquad ga\longmapsto a\bmod R,
          \qquad C=EE^*,\qquad \Lambda_0=E\Gamma .
~~~

Here $`E^*`$ denotes the adjoint. The map is onto by $w\ge\deg f$, so $C$ is positive definite. In fact $`\Lambda_0`$ is the integral power basis lattice since $R$ is monic integral. The kernel on $\Gamma$ consists of the fitting multiples of $f$.

Identify $g(T)V$ with $`\mathbb Q[X]/(R)`$ as a module. Let $A,B$ be the multiplication matrices on $\mathcal R$ of the images of $g(T)u,g(T)v$ in this identification. The relation lattice is exactly the kernel on $\Gamma\oplus\Gamma$ of

~~~math
    (a,b)\longmapsto AEa+BEb,\qquad
    \Lambda=A\Lambda_0+B\Lambda_0,\qquad
    \overline C=ACA^*+BCB^* .
~~~

The displayed map is onto since $g(T)u,g(T)v$ generate $g(T)V$. Its image on the lattice is the full-rank lattice $\Lambda$, by rationality of the matrices.

For an onto Euclidean linear map $M$ and a full lattice $L$ whose image is a lattice, one has

~~~math
        \mathop{\mathrm{covol}}(L\cap\ker M)
           =\frac{\mathop{\mathrm{covol}}(L)\sqrt{\det(MM^*)}}
                         {\mathop{\mathrm{covol}}(ML)} .
~~~

Indeed complete a basis of the kernel lattice by lifts of an image basis. Projection of these lifts off the kernel gives the remaining volume factor for $L$, and $M$ multiplies that volume by $`\sqrt{\det(MM^*)}`$. Applying the identity to the two maps gives

~~~math
    e^{V_w(f)}= e^{V_w(g)}\frac{\sqrt{\det C}}{\mathop{\mathrm{covol}}\Lambda_0},
       \qquad
    e^{\mathcal D_w}= e^{2V_w(g)}\frac{\sqrt{\det \overline C}}{\mathop{\mathrm{covol}}\Lambda}.
~~~

Consequently the exact difference is

~~~math
     \boxed{\displaystyle
      \mathcal D_w-V_w(f)-V_w(g)
        =\ln\frac{\mathop{\mathrm{covol}}\Lambda_0}{\mathop{\mathrm{covol}}\Lambda}
            +\frac12\ln\frac{\det \overline C}{\det C}.}                       \tag{2}
~~~

## One integer polynomial

Consider

~~~math
         P_*(t)=\frac{\mathop{\mathrm{covol}}\Lambda_0}
                           {\mathop{\mathrm{covol}}\Lambda}
                               \det(B+tA).
~~~

It is integral, since up to sign this is the determinant in lattice bases of the map from $`\Lambda_0`$ to $\Lambda$ with columns linear in $t$ and integral coefficients. For each $P\mid R$ let $`a_P,b_P\in K_P`$ be the reductions modulo $P$ of the elements defining $A,B$. They cannot both vanish since these elements generate the unit ideal in $`\mathbb Q[X]/(R)`$. The filtration by the powers of $P$ on its primary component has $`e_P`$ successive quotients isomorphic to $`K_P`$, with the same multiplication on each. Hence

~~~math
       \det(B+tA)=
          \prod_{P\mid R}\prod_{\sigma:K_P\hookrightarrow\mathbb C}
                      (\sigma b_P+t\sigma a_P)^{e_P},
~~~

where the outer product takes each irreducible factor once. Thus $`P_*`$ is nonzero. For $`a_P\ne0`$ the corresponding roots are the negatives of the conjugates of $`\gamma_P=b_P/a_P`$, each counted $`e_P[K_P:\mathbb Q(\gamma_P)]`$ times. Coinciding roots from distinct factors add their multiplicities. By Gauss's lemma the product of the primitive minimal polynomials of $`-\gamma_P`$ with these multiplicities divides $`P_*`$ over the integers. The log Mahler measure of each primitive minimal polynomial is its degree times the absolute logarithmic height of a root, which is unchanged by negation. It follows that

~~~math
                \ln M(P_*)\ge\sum_P e_P d_P h(\gamma_P).              \tag{3}
~~~

Finally take $t$ uniform on the complex unit circle and set $`C_t=(B+tA)C(B+tA)^*`$, using conjugate transpose. Its average is $\overline C$ as defined in (2). Almost everywhere $`C_t`$ is positive definite. We have

~~~math
  \mathbb E\ln\det C_t
        =\ln\det C+2\mathbb E\ln|\det(B+tA)|
        \le\ln\det\overline C .
~~~

The inequality follows by applying $\ln z\le z-1$ to the eigenvalues of $`\overline C^{-1/2} C_t\overline C^{-1/2}`$ and averaging their sum. The finitely many polynomial zeros give only integrable logarithmic singularities. The circle formula for Mahler measure now yields

~~~math
       \ln M(P_*)\le
          \ln\frac{\mathop{\mathrm{covol}}\Lambda_0}{\mathop{\mathrm{covol}}\Lambda}
                +\frac12\ln\frac{\det\overline C}{\det C}
          =\mathcal D_w-V_w(f)-V_w(g).
~~~

Combining with (3) proves the lemma.
