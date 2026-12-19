# One set of sites for all larger alphabets

Let $z_1,\ldots,z_N$ be any list in an abelian group, with repetitions allowed. Write $h$ for the entropy in nats of the sum with independent fair bits. Let $r$ be the largest size of a subset of positions on which all binary sums are distinct. For $I\subseteq [N]$ put

~~~math
    V_{I,q}=\sum_{i\in I}X_i z_i,
       \qquad X_i\text{ independent uniform on }\{0,\ldots,q-1\}.
~~~

**Theorem.** There exists a single set $I$ of at most $C r$ positions such that for every integer $q\ge 2$,

~~~math
  \boxed{\displaystyle
      -\ln\max_y\Pr(V_{I,q}=y)\ge h-Cr-\frac{N-|I|}{q^2}.}             \tag{1}
~~~

In particular if $r>0$ and $q=\lceil\sqrt{2N/r}\rceil$, the loss is $O(r)$. Compared with the [short prefix bound](the-entropy-of-a-short-block-of-larger-digits.md), choosing the sites freely removes the logarithm in the error. The lower bound uses no assumption on the order of the steps.

## Choosing the sites

For a set $J$ write $\Lambda_J$ for the lattice of integer relations on the indicated sites. Define

~~~math
   B_t(J)=\min_{A\subseteq\Lambda_J}
                 \big((|J|-\mathrm{rank}\,A)t+\ln\det A\big),
    \qquad u=\ln\sqrt2 .
~~~

Here $A$ runs over sublattices, $\det$ is Euclidean covolume in the real span and $\det 0=1$. Write $M_t(J)$ for the minimizing lattice of largest rank. Choose **any inclusion-maximal** $I$ with $M_u(I)=0$.

We use the [lattice comparisons](sampling-powers-by-successive-lattice-costs.md#lattice-comparisons). A rank-$`j`$ orthogonal quotient of $M_t(J)$ has determinant at most $e^{tj}$, by comparison with its kernel. The projection of $\Lambda_J$ perpendicular to $M_t(J)$ has every positive rank-$`j`$ sublattice of determinant strictly greater than $e^{tj}$, by lifting and the tie rule. Also $M_t(J)$ is primitive in $\Lambda_J$ by saturation. Consequently any sublattice of $\Lambda_J$ whose orthogonal quotients all satisfy the first estimate lies in $M_t(J)$. Otherwise its image by the projection would have positive rank and would be a contraction of an orthogonal quotient, contradicting strictness.

The [binary atom and Sauer bounds](sampling-powers-by-successive-lattice-costs.md#a-weighted-bound) give, for $r>0$,

~~~math
       u|I|=B_u(I)\le48 r\big(1+\ln(1+|I|/r)\big),
           \qquad\text{so}\qquad |I|\ll r.                            \tag{2}
~~~

These two bounds apply to arbitrary lists. When $r=0$ every step is zero, and $I=\varnothing$ works.

## A relation for each omitted position

For $i\notin I$ let $`A=M_u(I\cup\{i\})`$. By maximality $A\ne0$, and the last added coordinate must be used. Otherwise deleting it would give a nonzero minimizer on $I$. Put $K=A\cap\mathbb R^I$, identifying relations on $I$ with their zero extensions.

The orthogonal quotient of $A$ by $K$ has rank one and length $L\le e^u=\sqrt2$. Since projection off $K$ preserves the integer coordinate $i$, its positive generator there is one and $L\ge1$. Thus some row $e_i+b_i\in A$, with $b_i\in\mathbb Z^I$, satisfies

~~~math
                     \|\mathrm{proj}_{K^\perp} b_i\|^2=L^2-1\le1 .     \tag{3}
~~~

Here perpendicular spaces are taken relative to real spans. For any primitive sublattice $K_0$ of corank $j\ge1$ in $K$, the orthogonal quotient of $A$ by $K_0$ has determinant $L\det(K/K_0)$ and rank $j+1$. Therefore

~~~math
         \det(K/K_0)\le e^{u(j+1)}/L\le e^{2uj}.
~~~

It follows that $K\subseteq M_t(I)$ for every $t\ge2u=\ln2$. If $\pi$ projects perpendicular to $M_t(I)$, then (3) gives $`\|\pi b_i\|\le1`$ for every omitted position. The rows $e_i+b_i$ are chosen independently of $t$.

## Adjoining all the rows

Fix $t\ge\ln2$. Let $D=M_t(I)$ have codimension $k$ on $I$. Adjoin the rows $e_i+b_i$ for all $i\notin I$ to a basis of $D$. The resulting relation lattice on $[N]$ has codimension $k$ since the added rows restrict to the identity on the omitted sites. Let $W$ have columns $\pi b_i$ in orthonormal coordinates on the $k$-dimensional perpendicular space. The new covolume is

~~~math
        \det D\,\sqrt{\det(1+W^{\mathsf T}W)}
              =\det D\,\sqrt{\det(1+WW^{\mathsf T})}.
~~~

Here $1$ denotes the identity of the indicated size. Since $\mathrm{tr}(WW^{\mathsf T})\le N-|I|$, the arithmetic mean bound on the eigenvalues gives

~~~math
   B_u([N])\le B_t(I)+\frac{k}{2}
            \ln\!\left(e^{2(u-t)}\left(1+\frac{N-|I|}{k}\right)\right).
                                                                         \tag{4}
~~~

For $k=0$ the correction is zero. For $k>0$, using $\ln y\le y-1$ and $e^{2(u-t)}\le1$ gives

~~~math
                     B_u([N])\le B_t(I)+(N-|I|)e^{-2t}.                \tag{5}
~~~

This is the determinant comparison. The [entropy comparisons (4) and (5)](the-entropy-of-a-short-block-of-larger-digits.md#a-lower-bound-on-the-negative-log-peak) give $h\le B_u([N])+Cr$ and $-\ln\max_y\Pr(V_{I,q}=y)\ge B_{\ln q}(I)-C|I|$. Both hold for any list, since the proofs use just the integer relation lattice, the binary Sauer bound and the Gaussian estimate. Taking $t=\ln q$ in (5) and applying (2) proves (1).
