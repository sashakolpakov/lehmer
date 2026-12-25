# A polynomial bound on the last lattice minimum

## A simultaneous model and a separating direction

Fix $C\ge1$, $t\ge2$ and $1\le k\le t$. Take a nontorsion algebraic unit $\alpha$ and $s\in\mathbb Z^k$. Let $\mathcal F$ be a finite family of nonzero integral Laurent polynomials in $k$ variables, vanishing at $\alpha^s$. Assume

~~~math
   \|x\|_\infty\le t^C\quad(x\in\mathop{\mathrm{supp}} F),
            \qquad \ln\|F\|_1\le t^C\quad(F\in\mathcal F).
~~~

In at least one member $`F_0`$ require that the exponents $s\cdot x$ are distinct. Thus $s\ne0$. There is no bound on the number of equations.

For any saturated lattice $\Lambda\subseteq\ker(s\cdot)$ let $`T_\Lambda`$ denote the subtorus defined by $Z^u=1$ for $u\in\Lambda$. As in the [hypersurface construction](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-subtorus-with-one-more-dimension), take a lattice of **least rank** $j$ such that $`T_\Lambda`$ contains an irreducible hypersurface $X$ over $\mathbb Q$ through $\alpha^s$ on which all the equations vanish. Such a choice exists by taking the whole kernel and the conjugates of the marked point in its one-dimensional torus. Put

~~~math
     G=\mathbb Z^k/\Lambda,\qquad \pi:\mathbb Z^k\longrightarrow G,
             \qquad \ell(\pi x)=s\cdot x,\qquad r=k-j\ge1 .
~~~

The group $G$ is free. Write $P$ for the primitive integral irreducible Laurent equation of $X$ in its character ring. In particular $P$ vanishes at the specialization $Y^g=\alpha^{\ell(g)}$, and

~~~math
                P\ \bigg|\ \sum_x [Z^x]F\, Y^{\pi x}
                                      \quad(F\in\mathcal F)
~~~

in $\mathbb Z[G]$ by Gauss's lemma. No cyclotomic equation in a character is possible. Such an equation at the mark would give a nonzero primitive character $g$ with $\ell(g)=0$ and equation $Y^g=1$, since $\alpha$ is nontorsion. But the monomials of $`F_0`$ remain distinct modulo $\mathbb Zg$ by their distinct $\ell$-values.

Let $\lambda$ be the last successive minimum of $\Lambda$ for the maximum norm, or one if $j=0$. Use $m$ for logarithmic Mahler measure. We prove

~~~math
       \boxed{\displaystyle
         \lambda\le t^{O_C(1)},\qquad
         m(P)\gg_C\big(k\ln(2t)\big)^{-3}.}                         \tag{1}
~~~

Moreover, for any set $B$ of at most $t^C$ distinct elements of $G$, a surjection $v:G\to\mathbb Z$ separates $B$ and satisfies

~~~math
       \boxed{\displaystyle
             \ln\max_{1\le i\le k}|v(\pi e_i)|
                          \ll_C k\ln(2t).}                           \tag{2}
~~~

Here $`e_i`$ are the coordinate vectors. The same direction can separate the support of the restriction of $`F_0`$ in addition to $B$, by the proof below.

## Charging the full degree of the torus

Use projective closures in the embedding $`[1:Z_1:\cdots:Z_k]`$. Denote the degree of $`T_\Lambda`$ by $E$, and the degree and primitive Chow height of $X$ by $e$ and $h$. The Chow height here and below is the log Mahler measure of the primitive integral Chow form. We first show

~~~math
                         E\,m(P)\le r h .                            \tag{3}
~~~

For integer $M\ge1$, among all degree-$`M`$ monomials in projective coordinates take one representative for each character obtained by restriction to $`T_\Lambda`$. Let $N$ be their number, and let $d$ be the dimension of their span on $X$. These are exactly the Hilbert functions of the two projective closures, as the monomials on the torus form distinct characters after repetition is removed. Thus

~~~math
              N\sim E M^r/r!,\qquad d\sim e M^{r-1}/(r-1)!
                               \quad(M\longrightarrow\infty).
~~~

Let $U\subseteq\mathbb Q^N$ be the space of relations on $X$. Its height is the log covolume of its integer lattice. The [coefficient isometry and Jensen argument](counting-labels-by-heights-of-generic-sections.md#hypersurfaces-in-a-subtorus-over-the-rationals) gives

~~~math
                          (N-d)m(P)\le h(U).
~~~

For the reverse bound use the [generic section heights](counting-labels-by-heights-of-generic-sections.md#a-section-pays-its-chow-height-once) over the purely transcendental field of hyperplane coefficients over $\mathbb Q$. In particular a section by $r-1$ independent generic hyperplanes gives $e$ distinct geometric points $`p_i`$ and

~~~math
       \sum_{i=1}^e H_\infty(p_i)\le h,\qquad
       H_2(w(p_i))\le M H_\infty(p_i)+\tfrac12\ln N ,
~~~

where $w$ evaluates the chosen monomials. Here $`H_\infty,H_2`$ use respectively the maximum and Euclidean norms at the circles, with the same finite-place terms. The section and height arguments apply over $\mathbb Q$ as explained in the [absolute version](counting-labels-by-heights-of-generic-sections.md#hypersurfaces-in-a-subtorus-over-the-rationals).

All $e$ points have the **same** height. Indeed the incidence variety of a point of $X$ and $r-1$ hyperplanes through it is irreducible over $\mathbb Q$, since over $X$ it is locally a product with projective spaces. It dominates the hyperplane parameter space with finite reduced generic fiber. That fiber is integral over the generic field by localization, so its geometric points form one Galois orbit. The statement also holds for $r=1$ with the empty tuple of hyperplanes. Passing from projective blocks to independent affine coefficient blocks and adjoining further independent variables preserve this transitivity by pure transcendence. The heights average over the Galois group, proving equality.

Use [enough independent sections](counting-labels-by-heights-of-generic-sections.md#enough-sections-to-test-all-the-monomials) so their evaluations span the annihilator of $U$, then keep just $d$ independent evaluation vectors. Each costs at most $Mh/e+\tfrac12\ln N$. The exterior-product height bound gives

~~~math
                 (N-d)m(P)\le d\left(Mh/e+\tfrac12\ln N\right).
~~~

Divide by $M^r$ and take the limit to obtain (3). Keeping the Hilbert function in this calculation retains the factor $1/(r-1)!$.

## Removing one lattice equation

Suppose $j\ge1$. In the real span of $\Lambda$ take a shortest nonzero Euclidean vector $u$ in the dual lattice. The [Euclidean transference theorem of Banaszczyk, Theorem 1 in Regev's notes](https://cims.nyu.edu/~regev/teaching/lattices_fall_2004/ln/transference.pdf#page=1) gives

~~~math
                    \|u\|_2\le j/\lambda
~~~

because the Euclidean last minimum is at least the maximum-norm one. The map $u\cdot:\Lambda\to\mathbb Z$ is onto by minimality of $`\|u\|_2`$. Its kernel $\Lambda'$ is saturated in $\mathbb Z^k$ and has rank $j-1$. Write $E',h'$ for the degree and Chow height of $`T_{\Lambda'}`$. We claim

~~~math
        E'\le 2(r+1)\|u\|_2 E,\qquad
        h'\le (r+2) E'\ln(k+1).                                     \tag{4}
~~~

For either torus of dimension $a$ let $K$ be the image of the standard simplex $`\mathop{\mathrm{conv}}(0,e_1,\ldots,e_k)`$ in its real character space. Use Lebesgue measure for which the character lattice has covolume one. The degree is $`a!\mathop{\mathrm{vol}}(K)`$. To see this and the height estimate together, take the set of distinct images of the vertices. It contains zero and generates the character lattice. The Chow form is the unmixed sparse resultant on this support, with coefficients in each block added over equal images. Indeed both incidence equations describe the closure of systems of $a+1$ hyperplanes having a common torus point. Points of the dense torus give a dense subset of the point-hyperplane incidence variety. The coefficient summations are projections after an integral unimodular change in each block, preserving irreducibility and primitivity.

The [sparse resultant degree formula and Sombra's Lemma 1.3](https://www.maia.ub.edu/~sombra/publications/res/res.pdf#page=1) apply with lattice index one and each mixed volume equal to $`a!\mathop{\mathrm{vol}}(K)`$. The family is essential since each support has full affine dimension. This gives the degree formula, and the [evaluation bound](https://www.maia.ub.edu/~sombra/publications/res/res.pdf#page=2) bounds the log modulus of the Chow form on the circles by $(a+1)\deg(T)\ln(k+1)$, since each combined coefficient block has one-norm at most $k+1$. Integrating gives the height bound in (4) for $a=r+1$.

The projection from the character space for $\Lambda'$ to that for $\Lambda$ has one-dimensional kernel, with lattice $\Lambda/\Lambda'\simeq\mathbb Z$ measured by $u\cdot$. The linear functional $u\cdot$ on the larger space is well defined because it kills $\Lambda'$. The two normalized volumes therefore disintegrate using $u\cdot$ as the fiber coordinate, as is seen by lifting a lattice basis of the smaller quotient and adjoining a generator of the kernel. The projection maps the larger simplex image onto the smaller. On every fiber the range of $u\cdot$ lies between the smallest and largest of $`0,u_1,\ldots,u_k`$, hence has length at most $`2\|u\|_2`$. Integration and the degree formula give the first inequality in (4).

## Two cuts and the last minimum

On $`T_{\Lambda'}`$ first cut by $`F_0`$, retaining an irreducible component over $\mathbb Q$ containing $X$. This is a proper cut by the distinct exponent condition. Another equation cuts the retained component properly, since otherwise that component on the torus would contradict minimality of $j$. After this second cut $X$ is a component by dimension. These statements hold for the projective closures by choosing components meeting the torus.

Clear Laurent monomials and homogenize the two equations. Their degrees are at most $D=2kt^C$ and their log coefficient one-norms at most $t^C$. Applying the [projective component inequalities](counting-labels-by-heights-of-generic-sections.md#cutting-a-projective-variety-over-the-rationals) twice gives

~~~math
                h\le D^2 h'+2 D E' t^C .
~~~

Together with (3) and (4) this yields

~~~math
          \lambda\,m(P)\le
             2 r(r+1)j \big(D^2(r+2)\ln(k+1)+2D t^C\big)
                        \le t^{O_C(1)} .                            \tag{5}
~~~

## Separating the characters

Choose independent vectors of $\Lambda$ of maximum norm at most $\lambda$. Solving the orthogonality equations over $\mathbb Q$ by a nonsingular $j$-column minor and clearing its determinant gives a basis of the rational orthogonal space consisting of integral vectors of maximum norm at most $(k\lambda)^j$. For $j=0$ use the coordinate basis. The bounds follow by expansion of minors.

Impose the inequalities separating distinct elements of $B$ and those separating distinct monomials of $`F_0`$. Each forbidden equality cuts out a proper hyperplane in the rational orthogonal space, since $\Lambda$ is saturated. If $L$ is the number of forbidden equalities, the grid of basis coefficients in $`\{0,\ldots,L\}`$ has a point outside their union, as each equality removes at most a fraction $1/(L+1)$. We have $L\ge1$ and

~~~math
           L\le t^{2C}+(2t^C+1)^{2k}.
~~~

Divide the resulting integral vector by its content. It induces a surjection $v:G\to\mathbb Z$, and with $`V=\max_i|v(\pi e_i)|`$ we have

~~~math
               V\le k(L+1)(k\lambda)^j,\qquad
               \ln(2V)\ll_C k\ln(2t\lambda).
~~~

Use a basis of $\ker v$ followed by a character mapping to one. In the last variable, the leading coefficient of the restricted $`F_0`$ is a single monomial times a nonzero integer. Thus $P$ has positive exponent span $`D_P`$ in that variable, since a divisor of span zero would divide that leading coefficient over the rational Laurent ring. Spans add under multiplication, so $`D_P\le 2kt^C V`$. The [one-variable measure estimate with unrestricted coefficients](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) and the exclusion of cyclotomic equations give

~~~math
             m(P)\gg(\ln(3D_P))^{-3}
                     \gg_C \big(k\ln(2t\lambda)\big)^{-3}.           \tag{6}
~~~

For $j\ge1$, (5) and (6) yield $`\ln\lambda\le O_C(\ln(2t))+3\ln\ln(2t\lambda)`$, which gives $`\ln\lambda\ll_C\ln(2t)`$ by absorption. This also holds for $j=0$. Substitution proves (1) and (2).
