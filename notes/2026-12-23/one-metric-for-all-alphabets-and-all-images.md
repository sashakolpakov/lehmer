# One metric for all alphabets and all images

## A minimum of affine functions

Use the [single projected cube](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube) for a monic integral polynomial $P$ of positive degree with unit constant term. Thus $S$ is the log number of binary remainders in $n$ places, $s=S/n$ is sufficiently small, and $M$ is the greatest-rank minimizer of log determinant plus $\ln\sqrt2$ times codimension among sublattices of the remainder kernel. Let $k$ be its codimension, $E$ orthogonal projection off $M$ in $k$ orthonormal coordinates, and $X=S-n\ln M(G)$ with $G$ the primitive gcd of its rows and $M(G)$ the Mahler measure. Write

~~~math
 K=E[-1/2,1/2]^n,\qquad \epsilon=k+s^{1/48}X.
~~~

For $M\subseteq\Lambda\subseteq\mathbb Z^n$ write $`S_j(\Lambda)`$ for the log number of distinct classes of $`\{0,\ldots,j\}^n`$ modulo $\Lambda$. For a lattice $R$ of rank $h$ in $\mathbb Z^n$ put

~~~math
          Z(R)=\sum_{|I|=h}|\det R_I|,
~~~

using column subsets of any matrix whose rows form a lattice basis. This positive integer is unchanged by an integral basis change, and $Z(0)=1$.

**Theorem.** Simultaneously for every such $\Lambda$ and every integer $j\ge1$,

~~~math
  \boxed{\displaystyle
   S_j(\Lambda)=
    \min_{M\subseteq R\subseteq\Lambda}
       \{\ln Z(R)+(n-\mathrm{rank}\,R)\ln j\}
                 +O(\epsilon).}                                      \tag{1}
~~~

One positive definite metric depending only on $E$ selects trials attaining (1) to the stated accuracy. The selected lattices are nested under simultaneous increases of $j$ and $\Lambda$. In particular, for any $`\Lambda_1,\Lambda_2`$ containing $M$ and integers $1\le a\le b$,

~~~math
   S_a(\Lambda_1\cap\Lambda_2)+S_b(\Lambda_1+\Lambda_2)
       \le S_a(\Lambda_1)+S_b(\Lambda_2)+O(\epsilon).                 \tag{2}
~~~

When $`\Lambda_1\subseteq\Lambda_2`$, exchange the two indices on the right to see that passing to the coarser image cannot increase the log gain from the larger alphabet by more than $O(\epsilon)$.

At an [exact minimum over nontorsion units](a-summable-doubling-bound-at-every-ordinary-minimum.md) one has $k\ln(1/s)\ll s^\delta X$ for some absolute $\delta>0$. Thus the error here is $O(s^{\delta'}X)$ for $\delta'=\min(\delta,1/48)$. The same estimate applies even when the subsequent quotient has torsion.

## The common metric

Remove any zero columns of $E$ in this construction. For columns $`v_i`$ minimize

~~~math
       \det A,\qquad A=\sum_i v_i v_i^{\mathsf T}/w_i,
             \qquad w_i>0,\quad \sum_i w_i=k.
~~~

A minimum is attained in the interior. Every nonzero column lies in a basis, whose term in Cauchy–Binet diverges as its weight tends to zero, since all other weights are at most $k$. The derivative of $\ln\det A$ in $`w_i`$ is $`-v_i^{\mathsf T}A^{-1}v_i/w_i^2`$. These derivatives agree at the minimum and their weighted sum is $-k$, so each is $-1$. In particular $T=A^{-1/2}$ gives the Lewis position

~~~math
     Tv_i=w_i u_i,\qquad \|u_i\|=1,\qquad
     \sum_i w_i u_i u_i^{\mathsf T}=I_k .
~~~

For the body $C=TK$ and every orthogonal projection $\pi$ to $r$ dimensions,

~~~math
        C\subseteq (\sqrt k/2)\mathbb B_2^k,\qquad
        1\le\mathop{\mathrm{vol}}_r(\pi C)\le e^{O(k)}.                 \tag{3}
~~~

The radius follows by Cauchy–Schwarz in each direction. The projected ball has volume at most $`(C_0\sqrt{k/r})^r\le e^{O(k)}`$ for $r>0$. For the lower bound use the volume formula for a sum of segments. With $`U_I`$ the matrix on $r$ projected columns $`\pi u_i`$,

~~~math
   \mathop{\mathrm{vol}}_r(\pi C)
   =\sum_{|I|=r}|\det U_I|\prod_{i\in I}w_i
   \ge\sum_{|I|=r}(\det U_I)^2\prod_{i\in I}w_i=1 .
~~~

The inequality uses Hadamard and the equality uses Cauchy–Binet. Volumes in dimension zero are one.

## The lattice minimum in this metric

Put $L=TE\Lambda$. In dimension $k$, write

~~~math
     F_L(t)=\min_{\Gamma\subseteq L}
         \{\ln\det\Gamma+(k-\mathrm{rank}\,\Gamma)t\}.
~~~

At each possible rank the least determinant is attained, by discreteness of the exterior-power lattice. Write $`V_L`$ for volume modulo $L$ on a fundamental domain, keeping Euclidean volume perpendicular to the lattice span. We claim

~~~math
                \ln V_L(jC)=F_L(\ln j)+O(k).                          \tag{4}
~~~

For the upper bound take any $\Gamma\subseteq L$, and project $jC$ off its span. Each fiber modulo $\Gamma$ has volume at most $\det\Gamma$. Passing to the quotient by $L$ can only decrease this volume of the image. Thus the upper estimate follows from (3).

For the lower bound, every central section $C\cap W$ satisfies the following covering property for a full lattice $\Delta$ in a nonzero subspace $W$,

~~~math
               W=\Delta+\frac{C_1}{\tau(\Delta^\vee)}(C\cap W),
                                                                         \tag{5}
~~~

where $\tau$ is the infimum of the determinant to the reciprocal rank over nonzero sublattices, and $`C_1`$ is absolute. To verify this use [Letwin, Reis and Rothvoss, Lemma 4.3](https://hexagonmath.org/pdf/2612.01564v1#page=13) as in the [projected covering (5)](the-half-logarithm-with-constant-loss-for-every-dimension.md#a-covering-at-the-square-root-scale). Take $g$ centered Gaussian with covariance $`\rho^2 I_k`$ for a small absolute $\rho$. Use a smooth odd function $f$ bounded by $1/2$ with $0\le f'\le1$ and $f'=1$ on $[-1/4,1/4]$. The vector and derivative matrix

~~~math
   Y=\sum_i w_i u_i f(\langle u_i,g\rangle),\qquad
   D=\sum_i w_i u_i u_i^{\mathsf T} f'(\langle u_i,g\rangle)
~~~

satisfy $Y\in C$, $\mathbb E Y=0$, $0\preceq D\preceq I$ and $\mathbb ED\succeq I/2$. Thus $`\mathbb E\|(I-D)v\|^2\le\|v\|^2/2`$. Gaussian integration by parts gives the lemma's derivative identity with vector $g/\rho^2$, of covariance $\rho^{-2}I$. This proves (5).

Choose a greatest-rank optimizer $\Gamma$ at $t=\ln j-c$ with $`C_1e^{-c}\le1/2`$, $c>0$ absolute. Set $`W=\mathop{\mathrm{span}}\Gamma`$, $r=k-\dim W$, and let $\pi$ project off $W$. By the [optimality tests](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#raising-the-last-threshold), $\Gamma$ is primitive in $L$, $e^t\Gamma^\vee$ is weakly stable and so is $e^{-t}\pi L$. Thus $(j/2)C\cap W$ fills $W$ modulo $\Gamma$ by (5), also trivially when $W=0$. Adding this section to a lift of each point of $\pi((j/2)C)$ fills its fiber in $jC$ modulo $\Gamma$. It follows that

~~~math
       V_L(jC)\ge\det\Gamma\,V_{\pi L}(\pi((j/2)C)).
~~~

By (3), the integral of $`\exp(-\|x\|^2/(2e^{2t}))`$ on $\pi((j/2)C)$ is at least $(j/2)^r e^{-O(k)}$. The periodized Gaussian on $\pi L$ has supremum at most $e^{O(k)}$ by Poisson summation and the [weakly stable bound at scale one](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). Hence $`\ln V_L(jC)\ge F_L(t)-O(k)`$. Since $`F_L`$ has all slopes between zero and $k$, this proves (4).

## Pulling the metric back to integer rows

The [projected volume formula (1)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube) and change of variables in (4) give

~~~math
 S_j(\Lambda)=\ln\det M-\ln\det T+F_{TE\Lambda}(\ln j)+O(\epsilon).    \tag{6}
~~~

Here $`\ker(TE|_{\mathbb Z^n})=M`$, so every trial $\Gamma\subseteq TE\Lambda$ has a unique inverse image $R$ containing $M$, and conversely. Let $\pi$ project off $\Gamma$. Then

~~~math
     Z(R)=\frac{\det M}{\det T}\det\Gamma\,
                         \mathop{\mathrm{vol}}_{n-\mathrm{rank}\,R}(\pi C).
                                                                         \tag{7}
~~~

Indeed $Z(R)$ equals $\det R$ times the volume of the orthogonal projection of $[-1/2,1/2]^n$ off $R$. This follows from the sum-of-segments formula and equality in absolute value of complementary minors of an orthogonal matrix. Also $\det R=\det M\det(ER)$. Under $T$, volume along the span of $ER$ scales by $\det\Gamma/\det(ER)$, and on the orthogonal quotient it scales by $\det T$ divided by this factor, by a block triangular determinant. The image of the quotient cube is $\pi C$, giving (7). By (3) this changes the trial cost in (6) by between zero and $O(k)$, proving (1).

Finally, lattice log determinants satisfy

~~~math
 \ln\det(\Gamma_1\cap\Gamma_2)+\ln\det(\Gamma_1+\Gamma_2)
       \le\ln\det\Gamma_1+\ln\det\Gamma_2 .
~~~

Indeed put $`W=\mathop{\mathrm{span}}\Gamma_1\cap\mathop{\mathrm{span}}\Gamma_2`$ and let $`D_i=\Gamma_i\cap W`$. The lattices are subgroups of one discrete lattice, so the spans are rational in it. In $W$ the determinant identity for $`D_1\cap D_2`$ and $`D_1+D_2`$ holds by finite indices. Off $W$ the volume of the concatenated projected bases is at most the product of their volumes by orthogonal projection. Multiplication proves the inequality.

At parameters $`t_1\le t_2`$, assigning the intersection to $`t_1`$ and the sum to $`t_2`$ preserves this inequality for the two trial costs by rank additivity. For nested ambient lattices this shows that greatest-rank optimizers are unique and nested, since adjoining the smaller optimizer cannot increase the larger optimum. For arbitrary ambient lattices use the intersection and sum as trials in (6). They correspond under $TE$ to the intersection and sum of the integer lattices because both contain $M$. This proves (2).
