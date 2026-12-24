# Symmetric powers of the relations between residue classes

## Many rows with independent choices

Let $p$ be an odd $n$-bit prime and $x$ have order at least $n$ modulo $p$. For a stride $q$, row $a$ consists of all $i\in[0,n)$ congruent to $a$ modulo $q$. Let $`S_J(x)`$ denote the natural log number of binary subset sums on sites $J$, evaluated at $x$.

Write $L=\ln\ln n$. Fix any $\eta>0$. Let

~~~math
                  \exp(L^2)\le Q\le n/2 .
~~~

For all but $O(\ln n/\ln Q)$ primes $q\in[Q,2Q]$, sample

~~~math
                     m=\lfloor q^{\eta/L}\rfloor
~~~

row labels uniformly without replacement. With probability $1-o(1)$ we can retain at least

~~~math
                       \boxed{(e^{-4\eta}-o(1))m}                     \tag{1}
~~~

of the sampled rows so that **every nonempty subset** $J$ of their combined sites satisfies

~~~math
                         S_J(x)\ge(\ln2/68)|J|.
~~~

If the full word has log count $o(n)$, the lower bound on these rows is $`(\ln2-o(1))|J|`$.

For example take $Q=\sqrt n$. The sample size then grows faster than every fixed power of $\ln n$. For any positive sample size $m'$ with $\ln m'=o(\ln q/L)$ one can retain a fraction $1-o(1)$ with probability $1-o(1)$. Indeed take a random $m'$-subset of the larger sample. The expected discarded fraction is at most $1-e^{-4\eta}+o(1)$ for every fixed $\eta>0$, so the minimum possible expected fraction tends to zero. Apply Markov's inequality.

Under the [additional hypotheses for exact injectivity](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#exact-injectivity-at-slow-inputs), for any fixed $C\ge1$ all readings on the retained rows with digits through $\lfloor n^C\rfloor$ can be made distinct. The fraction retained in (1) refers to the sample. The sample itself has $m/q\to0$.

## A determinant bound

Use the [formal row space](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#a-deterministic-inequality-for-the-row-labels) at a nontorsion algebraic unit $\alpha$. Let $q\ge2$ be any stride, $\beta=\alpha^q$, $b=\ln M(\beta)$, and $A\subseteq\mathbb Z/q$ have $m$ distinct representatives in $[0,q)$. At any finite width use the greatest-rank optimizer of log covolume plus $u\ge1$ times codimension among the integer relations on these rows. Group the coefficients by row, with $T$ representing the shift by $q$. Write $s$ for the rank of the optimizer over $\mathbb Q(T)$ and $r=m-s$.

Let $k\ge1$ be an integer. Suppose $B$ translates of $kA$ cover all but $a$ labels modulo $q$. Set $`N_j=\binom{j+k-1}{k}`$. If $`0<s`$ and $b>su$, then $r\ge1$ and

~~~math
 \boxed{\displaystyle
 b\le B N_r\left(\frac{k s u}{r}+\tfrac12\ln(k!)\right)
                +O\big((B N_r+a+s)(u+\ln q)\big) .}                 \tag{2}
~~~

The factor $1/r$ in the first term is important. A bound on each product of $k$ linear forms separately would charge the full determinant height for each column. Here we use the volume of the whole symmetric power. The estimate also allows incomplete coverage of the labels.

By the [module estimate (5)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#the-cost-of-a-common-system-of-polynomial-relations), we have an $s$-by-$`m`$ integral polynomial matrix $W$ of full formal row rank with

~~~math
            W(\beta)(\alpha^j)_{j\in A}=0,\qquad
                  h(W)\le su .
~~~

Here for any full row or column rank polynomial matrix $Z$, let $`g_Z`$ be the positive content of its maximal minors taken jointly, and put

~~~math
     h(Z)=\int_{|T|=1}\ln\left(\frac{\mathrm{vol}(Z(T))}{g_Z}\right).
~~~

Integrate with probability measure, taking the Euclidean volume of the rows or columns of smaller cardinality. Equivalently the volume is the Euclidean norm of the maximal minors. If every maximal minor vanishes at $\beta$, even one nonzero minor after content division gives $h(W)\ge b$ by the integral formula for Mahler measure. Thus $W(\beta)$ has rank $s$ and $r\ge1$.

Let $Y$ have as columns a basis of the kernel of $W$ over $\mathbb Q[T]$, multiplied by nonzero integer constants to clear coefficients. The kernel is a direct summand since the image is free. Consequently $Y$ has rank $r$ at every complex input, and its maximal minors have no common nonconstant polynomial divisor. The complementary maximal minors of $W$ are proportional, with the usual signs, to the maximal minors of $Y$ over $\mathbb Q(T)$. After dividing each tuple by its integer content the proportionality factor from $Y$ to $W$ is an integer polynomial. Indeed there is no polynomial denominator, and Gauss's lemma removes rational denominators. Its log measure is nonnegative, giving

~~~math
                          h(Y)\le h(W)\le su.                         \tag{3}
~~~

There is a vector $y$ with $`Y(\beta)y=(\alpha^j)_{j\in A}`$.

## Completing the matrix before estimating its volume

Let $`P_k(Y)`$ denote the $`N_m`$-by-$`N_r`$ matrix sending the vector of degree-$`k`$ monomials in $y$ to the degree-$`k`$ monomials in $Yy$, in ordinary unnormalized monomial bases. Set

~~~math
      \mathcal D=\mathop{\mathrm{diag}}
        \big(\underbrace{P_k(Y),\ldots,P_k(Y)}_{B},I_a\big),
                      \qquad D=B N_r+a .
~~~

Choose one representation for each covered label $j$ as a translating label plus a sum of $k$ members of $A$, with ordinary integer sum $`j+\nu_j q`$. From the corresponding block of $\mathcal D$ select the row for that monomial and multiply it by $`T^{-\nu_j}`$. For the $a$ uncovered labels use distinct identity rows. This makes a $q$-by-$`D`$ matrix $\Psi$. No selected row is repeated, because the translating label and multiplicities determine the residue. At $\beta$ its image contains $`v=(\alpha^j)_{0\le j<q}`$, by filling each block with the monomials in $y$ times the corresponding translating power and using the missing coordinates directly.

Write $l$ for the rank of $\Psi$ over $\mathbb Q(T)$, possibly smaller than $D$. Let $U$ be the cyclic shift taking a column $`(v_0,\ldots,v_{q-1})`$ to $`(v_1,\ldots,v_{q-1},Tv_0)`$. For a column $z$ of length $q$ form the $m$-by-$`q`$ matrix $K(z)$ with rows $z^{\mathsf T}U^j$ for $j\in A$. Every row of

~~~math
                              W K(z)
~~~

annihilates $v$ at $T=\beta$, since $U(\beta)v=\alpha v$.

We can choose $J=\lceil l/s\rceil$ vectors $z$ with integer entries between zero and $s$ so that stacking $WK(z)\Psi$ gives rank $l$ formally. To see this, suppose we have yet to span a quotient of dimension $e>0$ of the row space of $\Psi$. As $z$ varies the $s$ new rows in the quotient define a linear space of maps from $\mathbb Q(T)^s$ to this quotient. At every nonzero vector of the domain their values span the quotient. In fact for a nonzero row combination $f$ of $W$, the matrix $`\sum_{j\in A}f_j U^j`$ is invertible because $X^q-T$ is irreducible by Eisenstein at $T$.

Such a linear space contains a map of rank $\min(s,e)$. Otherwise take a map of greatest rank and a nonzero vector in its kernel. Every map in the space must send that vector into the image of the chosen map. This follows by adding an indeterminate multiple of the second map and examining the linear terms of minors one size larger, in bases where the chosen map is an identity block with zeros elsewhere. This contradicts the spanning property. A nonzero minor witnessing the new rank has degree at most $s$ in $z$, so it survives somewhere on the grid $`\{0,\ldots,s\}^q`$ by polynomial interpolation. This proves the claim by iteration.

Append $D-l$ rows of $\mathcal D$ to complete the column rank to $D$ formally. These suffice since $\mathcal D$ has full column rank. There are now $d'=Js-l$ excess rows, with $`0\le d'<s`$. Removing the last block of $s$ rows from the stack leaves independent rows, also after appending the $D-l$ rows, by the choice of the last block and of a complement. Thus we may complete to a square matrix by adding $d'$ columns supported on the last block using columns of $W$ there. Indeed restriction to the coordinates outside that block is already surjective. The last block therefore maps onto the $d'$-dimensional cokernel, and the columns of $W$ span that block. Choose $d'$ of them whose images form a basis.

The resulting determinant is nonzero over $\mathbb Q(T)$ and vanishes at $\beta$. The rank of the stacked blocks in the first $D$ columns drops to at most $l-1$ there, since $\Psi(\beta)$ has rank at most $l$ and contains the nonzero $v$ in its image. Even after adding $D-l$ rows and $d'$ columns the rank is at most $D+d'-1$.

## The cost of the symmetric power

The square matrix just constructed factors as

~~~math
 \mathop{\mathrm{diag}}(W^{\oplus J},I_{D-l})
                \ \mathcal A
                 \ \mathop{\mathrm{diag}}(\mathcal D,I_{d'}).
~~~

On the unit circle $`\|\mathcal A\|_{\mathrm{op}}\le C_0q^3`$ with $`C_0`$ absolute. Indeed the stack of the $K(z)$ has $Jm\le q^2$ rows of norm at most $s\sqrt q$, since $U$ is unitary there. The row selection giving $\Psi$ has norm one including the phases. The appended rows are coordinate selections, and the extra columns insert coordinates into the last block before multiplication by $W$. These two operations each contribute at most one to the norm bound.

Let $F$ be the determinant. Taking the exterior power of order $D+d'$ bounds

~~~math
      |F|\le \mathrm{vol}(W)^J
         (C_0 q^3)^{D+d'} \mathrm{vol}(P_k(Y))^B .
~~~

We have, with $`w=kN_r/r=\binom{r+k-1}{k-1}`$,

~~~math
  g_W^J g_Y^{Bw}\ \mid\ F
   \quad\text{in }\mathbb Z[T,T^{-1}],\qquad
 \mathrm{vol}(P_k(Y))\le (k!)^{N_r/2}\mathrm{vol}(Y)^w .              \tag{4}
~~~

For divisibility, use Cauchy–Binet on the factorization. For any prime $\ell$ put $Y$ in Smith form over the Gauss valuation ring at $\ell$ in $\mathbb Q(T)$. The sum of the $r$ valuations $`a_i`$ on the diagonal is $`v_\ell(g_Y)`$, since the valuation of an integral polynomial is the least coefficient valuation. Ordinary monomial substitution respects composition and invertible changes over this ring. For the diagonal map the nonzero diagonal entries of its symmetric power have valuations $`\sum_i I_i a_i`$ for all multiplicities $I$ of total $k$. Their sum is $`w\sum_i a_i`$ by symmetry. This proves the required divisibility for every maximal minor of $`P_k(Y)`$, and the other factors follow directly from the blocks.

For the volume inequality, use the singular value decomposition of $Y$ in orthonormal symmetric tensor bases. The singular values in degree $k$ are all the monomials of degree $k$ in the $r$ singular values, with product $\mathrm{vol}(Y)^w$. In these bases the matrix is $`D_m P_k(Y)D_r^{-1}`$, where $`D_j`$ is diagonal with entries $\sqrt{\binom{k}{I}}$ for $j$ variables. Returning to ordinary monomials on the output side contracts volumes, and on the input side costs at most $`(k!)^{N_r/2}`$. This proves (4).

The nonzero Laurent polynomial $`F/(g_W^J g_Y^{Bw})`$ still vanishes at $\beta$. Clearing negative powers preserves its log measure, which is at least $b$ by Gauss's lemma. Integrating the bounds yields

~~~math
 b\le J h(W)+(D+d')\ln(C_0 q^3)
            +B\left(w h(Y)+\tfrac{N_r}{2}\ln(k!)\right).
~~~

Use (3), $Js\le D+s$ and $`d'<s`$ to get (2).

## Sampling labels and covering part of the cycle

Take $m$ as in (1), and let $k=\lfloor L/\eta\rfloor$. Uniformly in the stated interval, $m\ge e^{\eta L}/2$, $`k<q`$ and $`N_m\le m^k\le q`$ for large $n$. First sample the labels independently with replacement. Two distinct multiplicity vectors of total $k$ have the same sum modulo $q$ with probability $1/q$, by conditioning on all but one label with different coefficients. Thus the expected number of ordered agreements including the diagonal is at most $`2N_m`$. By Markov and Cauchy–Schwarz, with probability $1-o(1)$,

~~~math
                         |kA|\ge N_m/(2L).
~~~

The same holds conditional on all labels being distinct since $m^2/q=o(1)$. Each translate can cover a fraction at least $`|kA|/q`$ of the remaining labels by averaging. We may therefore take

~~~math
            B=\lceil16 L^2 q/N_m\rceil,\qquad a\le qe^{-8L}.
~~~

This partial cover avoids paying a factor of $\ln q$ in $B$.

Suppose $b\gg q e^{-3L}$ and $1\le u\ll e^L$. As $\ln q\le\ln n=e^L$ and $\ln q\ge L^2$, we have $(m+a)(u+\ln q)=o(q e^{-3L})$. If $s>0$, we may apply (2) and absorb the terms in $a+s$. Since $\ln(k!)=O(k\ln k)$, this gives

~~~math
 e^{-3L}\ll e^{L+o(L)}\frac m r\frac{N_r}{N_m}
     = e^{L+o(L)}\prod_{i=1}^{k-1}\frac{r+i}{m+i}
     \le e^{L+o(L)}\left(\frac{r+k}{m}\right)^{k-1}.
~~~

As $k\sim L/\eta$ and $k/m=o(1)$, it follows that $r/m\ge e^{-4\eta}-o(1)$. For $s=0$ this is immediate.

## Returning to the original sites

Use the [common lift and stride exclusions](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#returning-to-the-prime-cycle). If the minimum binary log count per site on nonempty masks is already at least $\ln2/68$, retain all rows. Otherwise one unit $\alpha$ gives $`S_J(x)\ge S_J(\alpha)-\epsilon|J|`$ on every mask with $\epsilon\le0.000006$ and $\epsilon\to0$ if the minimum tends to zero. Outside $O(\ln n/\ln Q)$ primes we have $b=q\ln M(\alpha)\gg q e^{-3L}$. Take $u=\ln n$ at width $n$. The $r$ nonpivot rows have $`S_J(\alpha)\ge(\ln2-o(1))|J|`$ on every subset by [the projection estimate (4)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#a-deterministic-inequality-for-the-row-labels). This proves (1) and the assertion for vanishing full rate.

Under the [extra hypotheses](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#exact-injectivity-at-slow-inputs) use the reducing unit with $H=\ln M(\alpha)=o(1)$ and degree $d$ satisfying $d\ln n=o(n)$. For fixed $C\ge1$ a nonzero algebraic digit difference has log absolute norm at most $`nH+(C+1)d\ln n<\ln p`$, so any modular collision lifts to zero. The rank argument applies at $u=(C+1)\ln n$. The projection estimate excludes a nonzero relation of Euclidean norm below $e^u$ on the retained rows, and all digit differences have norm at most $n^{C+1/2}$. This proves exact injectivity.
