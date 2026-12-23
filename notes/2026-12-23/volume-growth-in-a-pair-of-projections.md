# Volume growth in a pair of projections

## The normalized projection

Let $E$ be a rational subspace of $\mathbb R^a$. Write $`\pi_E`$ for orthogonal projection, $`K_a=[-1/2,1/2]^a`$ and use Euclidean volume in each span. Define

~~~math
   \mathcal V(E)=
    \frac{\mathop{\mathrm{vol}}_E(\pi_E K_a)}
         {\det(\pi_E\mathbb Z^a)}
      =\mathop{\mathrm{vol}}_E(\pi_E K_a)\det(E\cap\mathbb Z^a).
~~~

Determinants of lattices are covolumes. In dimension zero the volume of the singleton and the lattice determinant are both one. The projected group is a lattice since the projection matrix is rational and its columns span $E$. Its dual in $E$ is $E\cap\mathbb Z^a$, giving the equality. Also $\mathcal V(E)\ge1$. Indeed rounding the coordinates of any point of $E$ and projecting back covers $E$ by translates of $`\pi_E K_a`$ by the projected lattice. Integrating the covering multiplicity over a fundamental domain proves the claim.

Let $W\subseteq\mathbb R^m\oplus\mathbb R^m$ be rational. Suppose its projections on both copies are $V$ and

~~~math
          \{v:(v,0)\in W\}=\{v:(0,v)\in W\}=C .
~~~

Both $V$ and $C$ are rational. Write $U=V\cap C^\perp$, thereby identifying $V/C$ isometrically with $U$. Then

~~~math
         W=(C\oplus C)\ \oplus\ \{(u,Tu):u\in U\}
~~~

orthogonally for an invertible linear map $T$ of $U$. Indeed removing the two $C$ components gives a subspace of $U\oplus U$ projecting onto each copy with zero kernels.

Suppose that for a monic integer polynomial $P$ and an integer $q\ge1$, the eigenvalues of $T$ include the $`q`$th powers of the roots of $P$, counting multiplicities, including coincidences after powering. Write $`H_P=\sum_{P(\alpha)=0}\ln\max(1,|\alpha|)`$ with multiplicity. Put $c=\dim C$ and let $f$ count the eigenvalues of $T$ of modulus greater than one with multiplicity.

**Theorem.** We have

~~~math
      \boxed{\displaystyle
        \mathcal V(W)\ge
           \binom{c+f}{f}^{-1} e^{qH_P}
                     \mathcal V(V)\mathcal V(C).}                    \tag{1}
~~~

In particular if $\dim W\le2k$, then

~~~math
         \ln\mathcal V(W)\ge\ln\mathcal V(V)+qH_P-2k\ln2,
~~~

since $c+f\le\dim W$ and $\mathcal V(C)\ge1$. There is no binomial loss if $C=0$. The statement also applies when the specified eigenvalues occur on an invariant subspace or on a quotient by one, by block triangularity. It requires no diagonalizability or orthogonality of the eigenspaces.

## The integer lattice and the change of variables

Put $`\Lambda_E=E\cap\mathbb Z^a`$ for any of these subspaces, in its own ambient dimension. Set $`J=\sqrt{\det(I+T^*T)}`$, where $`T^*`$ denotes the Euclidean adjoint. The projection of $`\Lambda_V`$ onto $U$ is a lattice of determinant $`\det\Lambda_V/\det\Lambda_C`$. Indeed the kernel is $`\Lambda_C`$, and one may join a basis of this kernel to lifts of a basis of the image, then take volumes in the orthogonal splitting.

The projection of $`\Lambda_W`$ onto the graph is a lattice over a full rank subgroup of $`\pi_U\Lambda_V`$. Its first coordinates belong to that lattice, and it spans the graph since $`\Lambda_W`$ spans $W$. The graph map $u\mapsto(u,Tu)$ multiplies volume by $J$. The kernel on $`\Lambda_W`$ is $`\Lambda_C\oplus\Lambda_C`$. The same basis calculation now gives

~~~math
         \det\Lambda_W\ge
             (\det\Lambda_C)^2 J\frac{\det\Lambda_V}{\det\Lambda_C}
             =J\det\Lambda_C\det\Lambda_V .                            \tag{2}
~~~

Let $`A=\pi_V K_m`$, $`B=\pi_C K_m`$. On $V\oplus V$ use the map

~~~math
       R(a+u,b+v)=(a,b,u+T^*v)
                \quad (a,b\in C,\ u,v\in U).
~~~

Its kernel is the orthogonal complement of $W$ within $V\oplus V$, and $`RR^*`$ has diagonal blocks $`I_C,I_C,I+T^*T`$ with zero off-diagonal blocks. Thus its restriction to $W$ multiplies volume by $J$. Since $W\subseteq V\oplus V$,

~~~math
            J\mathop{\mathrm{vol}}_W(\pi_W K_{2m})
                         =\mathop{\mathrm{vol}}(R(A\times A)).           \tag{3}
~~~

This Jacobian cancels the graph factor in (2).

## Expansion inside the slices

Let $F\subseteq U$ be the real invariant subspace of $`T^*`$ corresponding to the eigenvalues of modulus greater than one, using generalized eigenspaces and grouping conjugate pairs. Then $\dim F=f$ and $`\Delta=|\det(T^*|_F)|\ge e^{qH_P}`$. For every compact convex body $D\subseteq U$ and $`0<\theta\le1`$ we have

~~~math
        \mathop{\mathrm{vol}}_U(D+\theta T^*D)
                  \ge\theta^f\Delta\,\mathop{\mathrm{vol}}_U(D).          \tag{4}
~~~

Indeed let $`D_0`$ be any nonempty slice of $D$ parallel to $F$. In each fiber of $D$ over $F^\perp$ in $U$ take one point $y$. Then $`y+\theta T^*D_0`$ lies in one fiber of the sum, with the base point translated by a fixed vector independent of $y$. This fiber has volume at least $`\theta^f\Delta\mathop{\mathrm{vol}}_f(D_0)`$. Integrate over the projected base of $D$ and take the supremum over $`D_0`$. The base volume times this supremum is at least $`\mathop{\mathrm{vol}}_U(D)`$. This also proves (4) for lower-dimensional nonempty slices, for which the right side vanishes if their volume in $U$ is zero.

For $a\in B$ write $`A_a=\{u\in U:a+u\in A\}`$. At $(a,b)$ the slice of $R(A\times A)$ is $`A_a+T^* A_b`$. Fix $a$. For every $b\in\theta a+(1-\theta)B$, convexity shows that $`A_b`$ contains a translate of $`\theta A_a`$. Thus on a subset of $B$ of volume $`(1-\theta)^c\mathop{\mathrm{vol}}_C(B)`$, the slice volume is at least

~~~math
                  \theta^f\Delta\mathop{\mathrm{vol}}_U(A_a).
~~~

When $f>0$, integrate this lower bound by level sets in $b$. The resulting coefficient of $`\Delta\mathop{\mathrm{vol}}_U(A_a)\mathop{\mathrm{vol}}_C(B)`$ is at least

~~~math
          \int_0^1 f\theta^{f-1}(1-\theta)^c\,d\theta
                          =\binom{c+f}{f}^{-1},
~~~

by integration by parts. For $f=0$ use that every slice contains a translate of $`A_a`$ and $\Delta=1$. Integrate in $a$ to obtain

~~~math
       \mathop{\mathrm{vol}}(R(A\times A))\ge
          \binom{c+f}{f}^{-1}\Delta
                     \mathop{\mathrm{vol}}_V(A)\mathop{\mathrm{vol}}_C(B).
~~~

Combining with (2) and (3) proves (1).
