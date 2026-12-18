# What an ordinary subset sum predicts about a partition coefficient modulo thirteen

Let $B_0,\ldots,B_{n-1}$ be independent fair bits, $m=\lfloor n/2\rfloor$ and
~~~math
 W=\sum_{i=0}^{n-1}B_iw_i,\qquad
 K=1+\sum_{j=0}^{m-1}2(B_{2j}+B_{2j+1})13^{j+1}.
~~~
The weights $w_i$ lie in any finite abelian group. For the original problem one takes $w_i=x^i$ in $\mathbb F_p$, $n=\lceil\log_2p\rceil$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Write $`Y=|\mathop{\mathrm{supp}}W|`$. For each set $S$ of allowed odd sizes define $P_S(u)=\prod_{a\in S}(1+u^a)^{24}$ and $Z_k(S)=[u^k]P_S(u)^k$. Both the additive sum and the partition index use the same bits.

For the full set $S_0$ of positive odd sizes let $L=Z_K(S_0)\bmod13$. Write $\pi(0)=168/2196$ and $\pi(b)=169/2196$ for each $b\ne0$. Then for absolute constants $C$ and $c=10^{-14}$,
~~~math
 \begin{aligned}
 d_{\rm TV}(\mathcal L(W,L),\mathcal L(W)\otimes\pi)&\le C\sqrt{Y}\,e^{-cn},
 \\ \Pr(W=w)\,d_{\rm TV}(\mathcal L(L\mid W=w),\pi)&\le C e^{-cn}
               \qquad (w\in\mathop{\mathrm{supp}} W).
 \end{aligned} \tag{1}
~~~
In particular, if *any* test of the ordinary endpoint and partition residue distinguishes their actual joint distribution from independent draws with advantage $\eta$, the first $n$ powers already have at least $(\eta/C)^2e^{2cn}$ distinct ordinary subset sums. Every fiber of mass at least $e^{-cn/2}$ supplies each of the thirteen residue classes in its stated proportion up to $O(e^{-cn/2})$. The estimates also hold for a vector of several additive observations, with $Y$ their joint support size.

There is a contrasting law for the arithmetic selector at any fixed threshold $0<s\le\ln\tau$, where $\tau$ is the degree-ten benchmark. If its first omitted width exists, some $\kappa_s>0$ satisfies
~~~math
                     \Pr(13\nmid Z_K(S_s))\ll_s e^{-\kappa_s n}.       \tag{2}
~~~
In particular the two laws are distinguished even when the base-$`13`$ index uses just the independent pairs of bits specified above. Proving that (2) fails for the actual selector at a fixed positive threshold would prove a gap. Finding a bias $\eta=e^{-o(n)}$ in (1) for all residual multipliers would instead give the exponential growth directly. Neither arithmetic assertion follows from the conditional laws. [Score selector and the common zero at index thirty](how-closely-the-score-partition-counts-can-follow-the-modular-coefficients.md#why-one-zero-coefficient-matters)

## The three digit matrices under arbitrary phases

For $S_0$, after the initial base-$`13`$ digit $1$ the coefficient state is the nonzero column $(11,8,5)$. Each further digit $e$ acts on it by a matrix $T_e$ over $\mathbb F_{13}$, and the constant coordinate of the final state is $L$. Leading zero digits preserve the output. All thirteen matrices are invertible. We use only
~~~math
 A=T_0=\begin{pmatrix}1&0&0\\7&8&0\\9&0&8\end{pmatrix},
 \qquad B=T_2=\begin{pmatrix}12&7&1\\11&12&7\\0&3&9\end{pmatrix},
 \qquad T_4 .
~~~
Let $`\Omega=\mathbb F_{13}^3\setminus\{0\}`$, and let $U_g$ act on column probability vectors by the permutation $v\mapsto gv$ of $\Omega$. The uniform probability on $\Omega$ projects to $\pi$. [Matrices of the full modular period](the-genus-and-coefficient-disagreements-of-the-partition-series-modulo-a-prime.md#positive-lower-density-at-the-single-prime-thirteen)

For a character $\chi$ of the additive group, a pair of bits updates its vector Fourier coefficient by
~~~math
 \tfrac14\bigl(U_A+(\xi+\nu)U_B+\xi\nu U_{T_4}\bigr),
 \qquad \xi=\chi(w_{2j}),\quad \nu=\chi(w_{2j+1}).
~~~
Use counting-measure Euclidean norm on $\mathbb C^\Omega$. Every such average contracts norm. A product of three consecutive averages has squared norm at most $1-\epsilon_0$ on the mean-zero space, uniformly over all six phases, where
~~~math
                      \epsilon_0=\frac{1}{2196(790\cdot64)^2}.
~~~

To prove this, let $f$ be a mean-zero unit vector and write $1-\epsilon$ for the squared norm of its image under the product. The product averages $64$ unit vectors, one for each choice of six bits with its unit scalar phase. Their mean squared distance from their average is $\epsilon$, so each lies within $8\sqrt\epsilon$ of it. Compare the all-zero choice to a choice with one bit flipped in pair $j$, $0\le j\le2$. Undoing the all-zero permutation shows that $U_{V_j}f$ is within $16\sqrt\epsilon$ of a scalar multiple of $f$ of modulus one, with
~~~math
                 V_j=A^{-j}(A^{-1}B)A^j .
~~~
The inverse satisfies the conjugate phase estimate too. By the triangle inequality, $U_R f$ and $U_T f$ are within $64\sqrt\epsilon$ of $f$, for $R=[V_0,V_1]$ and $T=[V_0,V_2]$, with $[g,h]=ghg^{-1}h^{-1}$. The phases cancel.

## A transitive action certified in dimension three

Direct multiplication over $\mathbb F_{13}$ gives
~~~math
  R=\begin{pmatrix}0&1&6\\10&2&0\\9&1&12\end{pmatrix},\quad
  T=\begin{pmatrix}7&10&11\\9&0&8\\8&4&8\end{pmatrix},\quad
  C=RT=\begin{pmatrix}5&11&4\\10&9&9\\12&8&8\end{pmatrix},\quad C^{61}=3I .
~~~
In particular $C$ has order $183$: $3$ has order three, $C$ is not scalar, and $C^{61}=3I$ precludes order three (otherwise $C^{61}=C$). Its characteristic polynomial is irreducible. Otherwise its semisimple eigenvalues belong to $\mathbb F_{13^2}$, whose multiplicative group order $168$ is prime to $61$, and its unipotent part has order a power of $13$. Thus $C$ acts by multiplication by an element of order $183$ in the cubic field, and each nonzero orbit has $183$ members.

For $e=(1,0,0)^{\mathsf T}$ put $b(v)=\det(v,Cv,C^2v)$. The determinant of $C$ is one since it is a product of commutators. Therefore $b$ is constant along each $C$-orbit. For $u=1,\ldots,12$, respectively, one has $b(R^{j_u}e)=u$ with
~~~math
                 (j_1,\ldots,j_{12})=(1,7,31,23,14,11,2,0,15,3,10,4).
~~~
These identities use the three displayed matrices and may also be obtained by the recursions $v_0=e$, $v_{i+1}=Rv_i$ and $b(v_i)=\det(v_i,Cv_i,C^2v_i)$. The twelve orbits are disjoint and account for all $2196$ vectors. Every point is thus reached from $e$ by a word in $R,T$ of length at most $2\cdot182+31=395$.

Pointwise differences of $f$ along $R,T$ edges have magnitude at most $64\sqrt{\epsilon}$. Between any two coordinates they have magnitude at most $790\cdot64\sqrt\epsilon$ by paths through $e$, allowing inverse edges. Since $f$ has mean zero this bounds its maximum magnitude, and its squared norm is at most $2196(790\cdot64)^2\epsilon$. This proves the claimed contraction with no restrictions on the character or the weights.

## Conditioning on the endpoint

Start the Fourier evolution with the point mass of the initial state minus the uniform probability. The permutation matrices fix uniform probability, so the transform of the joint law less the product of the endpoint law and uniform probability evolves by exactly the pair operators. A remaining unpaired bit multiplies the transform by a scalar of magnitude at most one. For each $\chi$ the Euclidean norm is bounded by $(1-\epsilon_0)^{\lfloor n/6\rfloor/2}\le C_0 e^{-cn}$, since $\epsilon_0/12>10^{-14}$. Vector-valued Fourier inversion bounds the Euclidean norm of the difference at each endpoint by the same quantity. Parseval bounds its squared norm summed over all endpoints by $C_0^2 e^{-2cn}$. Applying Cauchy–Schwarz on the $2196Y$ possible pairs gives the first assertion in (1), and applying it just on $\Omega$ gives the second. Projection to the constant coordinate preserves these upper bounds. [Finite-group Plancherel formula](https://personal.math.ubc.ca/~cass/research/pdf/FiniteGroups.pdf#page=28)

Finally suppose the arithmetic selector omits a width. It is then a finite set with $13\mid Z_{30}(S_s)$. Its coefficient states are polynomials of degree below $D=24\sum_{a\in S_s}a$. With $b=\lceil\log_{13}D\rceil$, the digit string consisting of $b$ zeros, digits $4,2$, and $b$ more zeros sends every state to zero. Each of our independent digits is zero or four with probability $1/4$ each and two with probability $1/2$. Thus the string of length $\ell=2b+2$ has probability $q=4^{-(2b+1)}/2$ in each disjoint group of $\ell$ random digits. The chance that none of these groups kills the state is at most $(1-q)^{\lfloor m/\ell\rfloor}$. This proves (2). [Polynomial states and the killing word](how-closely-the-score-partition-counts-can-follow-the-modular-coefficients.md#why-one-zero-coefficient-matters)

## Reading two words conditioned to have equal subset sums

Let $(W',L')$ be an independent copy and $u=\Pr(W=W')$. There is an absolute $C_1$ such that
~~~math
 d_{\rm TV}\bigl(\mathcal L(L,L'\mid W=W'),\pi\otimes\pi\bigr)
                   \le C_1 e^{-cn}/\sqrt u.                             \tag{3}
~~~
For example, if two words drawn uniformly subject to their endpoints agreeing have the same modular residue more often or less often than $\sum_b\pi(b)^2$ by $\eta>0$, then
~~~math
        \Pr(W=W')\le (C_1/\eta)^2 e^{-2cn},\qquad
        \max_w\Pr(W=w)\le (C_1/\eta)e^{-cn}.
~~~
This tests only pairs of binary words and compares no two different endpoint values. The same estimates apply when the event tested on the two residues is chosen as a function of their common endpoint, provided the null law retains that endpoint and attaches two independent $\pi$ samples to it.

Indeed Parseval in the preceding proof and Cauchy–Schwarz in the fixed state space give
~~~math
     \sum_w \Pr(W=w)^2
           d_{\rm TV}\bigl(\mathcal L(L\mid W=w),\pi\bigr)^2
                                      \le C_2 e^{-2cn}.
~~~
Conditionally on equality, the common endpoint has probabilities $\Pr(W=w)^2/u$, and the two labels are conditionally independent given that endpoint. Replacing each of their laws by $\pi$ costs at most twice the one-label distance. Averaging and applying Cauchy–Schwarz yields (3).
