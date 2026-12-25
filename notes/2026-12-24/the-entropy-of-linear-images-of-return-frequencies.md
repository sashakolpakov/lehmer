# The entropy of linear images of return frequencies

## A rank formula at the prime

Assume failure of uniform exponential growth. At any minimizing pair $(p,x)$ on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), let $n$ be the bit length of $p$, $`I=[0,n)\cap\mathbb Z`$ and

~~~math
   g_i=x^i\bmod p,\qquad
   S=\ln\left|\sum_{i\in I}\{0,g_i\}\right|,\qquad s=S/n\to0 .
~~~

Use $`g_i`$ also at negative indices. Write $`\chi_b(v)=\exp(2\pi\mathrm i b v/p)`$, $`X(b)=n^{-1}\sum_{i\in I}\chi_b(g_i)`$ and $`\omega(b)=X(b)/|X(b)|`$, with value one at zeros.

Take a fixed number $m$ of frequencies $`b_j`$ with the [return laws](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#repeated-positions-in-the-prime-cycle)

~~~math
    \nu_{r_j}(b)=\frac{|X(b)|^{2r_j}}{\sum_c|X(c)|^{2r_j}},
        \qquad 2r_j/S\to t_j\in(0,1).
~~~

For each $j$ let $`A_j`$ be the predicting center coupled to $`b_j`$ by the [whole-mask coupling (8)](patterns-of-predicted-positions-in-the-phases-of-a-return.md#coupling-the-whole-masks-by-a-short-prefix). Give $`\mathcal A=(A_1,\ldots,A_m)`$ **any joint law** with the prescribed marginals. Given $\mathcal A$, draw the frequencies independently, each from its original conditional law given $`A_j`$. This includes independent draws and, when the parameters and couplings agree, conditionally independent draws from a single common center.

Let $D(T)$ be any fixed $k\times m$ rational function matrix over $\mathbb Q$ with row rank $k$ over $\mathbb Q(T)$. Take integer shifts $`|d_j|\le Cn`$ for any fixed $C$. Form

~~~math
 \begin{aligned}
   Y&=D(x)\mathop{\rm diag}(x^{d_j})\,b\quad\text{in }\mathbb F_p^k,
   \\ V&=\mathop{\mathrm{span}}_{\mathbb Q}\{T^{i-d_j} e_j:i\in A_j,\ 1\le j\le m\},
   \\ R&=\dim_{\mathbb Q}\big(V\cap\mathop{\mathrm{row}}_{\mathbb Q(T)}D\big).
 \end{aligned}
~~~

Here $b$ is a column vector, and $`e_j`$ are coordinate rows. The intersection is in rational function rows. All fixed nonzero rational functions in the proof can be evaluated at $x$ with nonzero result for all sufficiently late inputs.

**Theorem.** Write $`I(Y)=-\ln\Pr(Y=y)|_{y=Y}`$ for the information content, and similarly for conditional information content. Uniformly in the shifts and the coupling of the centers,

~~~math
  \boxed{\begin{aligned}
     I(Y)&=k\ln p-sR+o_{L^1}(S),
     \\ I(Y\mid\mathcal A)&=k\ln p-sR+o_{L^1}(S),
     \\ \mathsf H(Y)&=k\ln p-s\,\mathbb E R+o(S).
  \end{aligned}}                                                       \tag{1}
~~~

The first two errors have mean absolute value $o(S)$. More rows that are rationally dependent on the specified ones do not change the information, since the same dependencies hold at $x$.

For a constant matrix put $`J_i=\{j:i+d_j\notin A_j\}`$. Then

~~~math
               R=\sum_{i\in\mathbb Z}
                         \big(k-\mathop{\mathrm{rank}}_{\mathbb Q}D_{J_i}\big)
~~~

where $`D_J`$ retains the columns in $J$. Indeed at each exponent the coefficient in the row space must vanish on $`J_i`$ and otherwise is unrestricted there. In particular for a nonzero linear combination $`Y=\sum_j c_j x^{d_j} b_j`$ with fixed rational coefficients,

~~~math
      \boxed{\displaystyle
          R=\left|\bigcap_{j:c_j\ne0}(A_j-d_j)\right|.}              \tag{2}
~~~

For unshifted draws from a single center of density $t$, **every** constant rank-$`k`$ image has entropy $k(\ln p-tS)+o(S)$, including weighted differences for $k=1$. This gives the full individual deficit on every independent output coordinate. We also give the [empirical phase law for these combinations](#the-phases-of-a-linear-combination).

## Information in the inputs

Each $`A_j`$ ranges over $\exp(o(S))$ possibilities with $`|A_j|=(t_j+o(1))n`$. The whole-mask coupling and the shrinking phase arc give

~~~math
      \sum_{i\in A_j}|\chi_{b_j}(g_i)-\omega(b_j)|=o(n)
                                      \quad\text{in probability}.      \tag{3}
~~~

By the [return estimates](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#the-return-probability-and-the-common-endpoint), $`|X(b_j)|\to t_j`$ in probability and the log normalizer of $`\nu_{r_j}`$ is
$`\ln p-t_j(1-\ln t_j)S+o(S)`$. Thus $`\ln(p\nu_{r_j}(b_j))/S\to t_j`$ in probability. The positive part is bounded, and the expectation of the negative part is at most $1/S$ by summing the uniform tail bound $`\Pr(\nu_{r_j}(b_j)<e^{-u}/p)\le e^{-u}`$. Consequently

~~~math
          \mathsf H(b_j)=\ln p-t_j S+o(S).
~~~

Conditioning on its center can decrease this by at most $o(S)$. Conditional independence therefore gives

~~~math
   \mathsf H(b\mid\mathcal A)=m\ln p-s\,\mathbb E a+o(S),
             \qquad a=\sum_j |A_j|=\dim_{\mathbb Q} V .             \tag{4}
~~~

## Counting simultaneous phase constraints

Fix a dimension $h$ and a finite collection of integer polynomial rows of length $h$. Take any list of rows $`v_l=T^{i_l}P_l(T)`$ with $`P_l`$ from this collection, $`0\le i_l\le C'n`$ for fixed $C'$, linearly independent **over the rationals** as vector polynomials. Let $u$ range over $`\mathbb F_p^h`$, and prescribe arbitrary unit complex numbers $`\theta_l`$. Then the number of $u$ satisfying

~~~math
            \sum_l|\chi_1(v_l(x)u)-\theta_l|=o(n)
~~~

is at most

~~~math
                     p^h\exp(-s\,\#\{l\}+o(S)).                       \tag{5}
~~~

This applies uniformly for any fixed deterministic tolerance $o(n)$, including the empty list. Boundedly many unknown directions used in bounded products can also be allowed. Discretize the individual unknowns to accuracy $1/n$ in angle. The resulting polynomial factor in the count costs $o(S)$ in logarithms.

Indeed the [rare trial bound (6)](entropy-for-site-dependent-digits-at-every-position.md#rare-inputs-on-a-long-interval) at order infinity gives a probability at most $`\exp(-s\,\#\{l\}+o(S))`$ for zero when each row independently receives coefficient $0,1,-1$ with probabilities $1-s,s/2,s/2$. For each row in that minimization either a direction is retained, costing $H=\ln M(\alpha)\sim s$ by independence, or both signs are omitted at cost $s$. Here $\alpha$ is the fitted unit of degree $`d_\alpha`$ with $`d_\alpha\ln(6n)=o(S)`$. Use width $N=\lceil(C'+2)n\rceil$, with $NH\asymp S$. There are boundedly many trials per site by independence and the fixed collection. The [norm transfer to the prime](entropy-for-site-dependent-digits-at-every-position.md#reduction-and-upper-bounds) holds at this width as well. The norm of any nonzero coordinate of a difference at the unit is bounded by $`(C'' n)^{d_\alpha}\exp(O(nH))=\exp(o(n))<p`$. The degree tends to infinity, since bounded degree and bounded measure give only finitely many monic minimal polynomials. This norm argument proves also the assertion about fixed rational functions, by clearing denominators.

By orthogonality the probability of zero is the uniform mean over $u$ of the product of
$`1-s(1-\Re\chi_1(v_l(x)u))`$. Replacing the factors by exponentials costs $O(ns^2)=o(S)$ in the log, so

~~~math
            \ln\mathbb E_u\exp\left(
                  s\sum_l\Re(\overline{\theta_l}\chi_1(v_l(x)u))\right)
                                     \le o(S).
~~~

Indeed this first holds for $`\theta_l=1`$. For arbitrary directions expand the exponentials, retain terms giving zero total frequency and take absolute values. The exponential moment bound proves (5).

## Counting each fiber

Fix the centers. Choose $M=\lceil Cn\rceil$, put $`b'_j=x^{d_j-M}b_j`$ and $Y'=x^{-M}Y$. Thus $Y'=D(x)b'$, and the phase constraints in (3) use the coordinate rows

~~~math
                   T^{M+i-d_j}e_j \quad(i\in A_j)
~~~

on the new inputs $b'$. These rows form a basis of $W=T^M V$. Its intersection with the row space of $D$ still has dimension $R$.

Let $N(T)$ be a fixed polynomial matrix with integer coefficients whose $h=m-k$ columns form a basis over $\mathbb Q(T)$ of the right kernel of $D$. The rank conditions hold at $x$ by the fixed-function observation. Under the map $v\mapsto vN$ the image of $W$ has rational dimension $a-R$, since the kernel on rational function rows is the row space of $D$.

For any fixed $Y'$ the inputs are a particular solution plus $N(x)u$, with $`u\in\mathbb F_p^h`$. Keep $a-R$ independent images of the displayed coordinate rows. They have the form required in (5), using the rows of $N$. The particular solution only changes the target phases by known factors. Thus for a fixed output the number of inputs satisfying (3) is at most

~~~math
                         p^{m-k}\exp(-s(a-R)+o(S)).                   \tag{6}
~~~

Here and below take a deterministic tolerance $o(n)$ in (3) with success probability tending to one. In the counts we allow arbitrary choices of the $m$ mean directions.

## Counting possible outputs

To count the outputs we need bounded-coefficient equations from the kernel of $v\mapsto vN$ on $W$. Take a fixed integer $L$ larger than the maximum degree $`D_0`$ of the entries of $N$, using zero for an empty matrix. Partition the monomial indices $`M+i-d_j`$ into consecutive blocks of length $L$ from zero. Decompose $W$ as a direct sum of its coordinate subspaces $`W_l`$ on these blocks. We have

~~~math
                \sum_l \dim_{\mathbb Q}\ker(N|_{W_l})
                                 \ge R-O(n/L+1),                     \tag{7}
~~~

where $`N|_{W_l}`$ denotes right multiplication. Indeed the images are supported within their blocks extended by $`D_0`$ places on the right. Adding a block to its predecessors loses at most $`hD_0`$ in the sum of image dimensions through overlap. Subtract from $a$ to prove (7), with constant independent of $L$.

After removing the initial monomial of each block, there are only finitely many possible coordinate subspaces for fixed $L$. For each, take an integral polynomial row basis of its kernel over $\mathbb Q$ by clearing denominators. Each basis row $v$ is in the row space of $D$ over $\mathbb Q(T)$, so it has the form

~~~math
                         v=Q(T)^{-1} w(T) D(T)
~~~

with $w$ an integer polynomial row of length $k$ and $Q$ a common nonzero integer polynomial for the finite list. Restore each block's initial monomial $T^l$ where $l$ is its starting index. The resulting rows $T^l w$ are independent over $\mathbb Q$, since any dependence would give one on the kernel basis rows over all blocks.

Now test $Y'/Q(x)$ on these rows. Each character equals the character on the corresponding $T^l v$ evaluated at $b'$, and thus by (3) it approximates a product of powers of the $m$ mean directions. The sum of distances is $o(n)$ for fixed $L$ by the triangle inequality. Each coordinate is used a bounded number of times with bounded coefficients, with both bounds allowed to depend on $L$. By (5) and (7), the number of possible outputs satisfying these conditions is at most

~~~math
                      p^k\exp(-sR+O(S/L)+o_L(S)).                    \tag{8}
~~~

The subscript in $`o_L`$ means the limit at fixed $L$. The constant in $O(S/L)$ is independent of $L$.

## From counts to information

Let $\mathcal G$ be the event of the phase constraints (3) with the chosen tolerance. Given $Y,\mathcal A$ and success, (6) bounds the input entropy by $(m-k)\ln p-s(a-R)+o(S)$. On failure use $(m-k)\ln p$, the log of the full fiber size. Revealing success or failure costs at most $\ln 2$ nats and the correction on failures is $o(S)$ in expectation since $sa\le mS$. Subtracting the resulting conditional bound from (4) gives

~~~math
                 \mathsf H(Y\mid\mathcal A)
                            \ge k\ln p-s\,\mathbb E R-o(S).          \tag{9}
~~~

Take $J=I(Y\mid\mathcal A)$ and $`J_0=k\ln p-sR`$. At fixed centers (8) gives

~~~math
     \Pr\big(\mathcal G,\ J>J_0+C_0 S/L+o_L(S)+u\mid\mathcal A\big)
                                                \le e^{-u}
                         \qquad(u\ge0)
~~~

for a sufficiently large fixed $`C_0`$, by summing the probabilities of outputs below the corresponding probability threshold. Over the full range we also have $`\mathbb E(J-k\ln p)_+\le1`$ by the same tail bound on $p^k$ values. Thus the expected positive part of $`J-J_0`$ is at most $`C_0 S/L+o_L(S)`$, including the possible $mS$ correction on the event of failure times its probability. First let $n$ and then $L$ tend to infinity. This proves the positive part is $o(S)$, and (9) gives the negative part as well.

Finally $I(Y)-I(Y\mid\mathcal A)=I(\mathcal A)-I(\mathcal A\mid Y)$ has mean absolute value at most $2\mathsf H(\mathcal A)=o(S)$. This proves (1).

## A polynomial multiplier compared with a constant

As an illustration take two independent draws conditional on one common center $A$ of density $t+o(1)$, without shifts. For fixed nonzero integer $c$ and nonzero Laurent polynomial $P$ over $\mathbb Q$, take $`Y=c b_1-P(x)b_2`$. Put $`V_A=\mathop{\mathrm{span}}_{\mathbb Q}\{T^i:i\in A\}`$. The rank in (1) equals

~~~math
                   R=\dim_{\mathbb Q}\{f\in V_A:Pf\in V_A\}.
~~~

Writing $`B_h(A)=|(A+h)\setminus A|`$, we obtain

~~~math
   \frac{\max_{h\in\mathrm{supp}\,P} B_h(A)}{|\mathrm{supp}\,P|}
         \ \le\ |A|-R\ \le\ \sum_{h\in\mathrm{supp}\,P} B_h(A).
~~~

The middle quantity is the rank of multiplication by $P$ followed by restriction to exponents outside $A$. For each $h$ the columns indexed by $i\in A$ with $i+h\notin A$ give at least $`B_h(A)`$ distinct nonzero rows. Each independent column covers at most $`|\mathrm{supp}\,P|`$ rows and a column basis covers all nonzero rows. For the upper bound count all possible nonzero rows.

Consequently $\mathsf H(Y)=\ln p-tS+o(S)$ exactly when $`\mathbb E B_h(A)=o(n)`$ for every exponent of $P$. For $P=1-T^h$ with $h\ne0$ the extra rank $`|A|-R`$ is exactly $`B_h(A)`$. For the monomial $P=T^h$ one may allow $`|h|\le Cn`$ depending on $n$, by (2).

## The phases of a linear combination

Take (2) with integer coefficients, and put

~~~math
       C_*=\bigcap_{j:c_j\ne0}(A_j-d_j),\qquad
       \Omega=\prod_j \omega(b_j)^{c_j}.
~~~

For each choice of centers allow a prescribed family of $\exp(o(S))$ sets $U$ of integers in $`[-C'n,C'n]`$ for fixed $`C'>C+1`$. Then in probability and mean

~~~math
     \frac1n\max_U\left|\sum_{i\in U}\chi_Y(g_i)
                     -\Omega|U\cap C_*|\right|\longrightarrow 0 .    \tag{10}
~~~

Indeed the sum of phase errors on $`C_*`$ is $o(n)$ on $\mathcal G$ by (3). If the sum over some $`U\setminus C_*`$ has magnitude at least $\epsilon n$, one of four quarter turns gives real part at least $\epsilon n/2$. Rotate the phases on $`C_*`$ separately using a mesh of size $O(n)$ for $\Omega$. The exponential moment just after (5) applied on $`U\cup C_*`$ then bounds the number of exceptional outputs at fixed centers on $\mathcal G$ by

~~~math
                      p\exp(-s|C_*|-\epsilon S/2+o(S)).
~~~

Here the tested monomials are distinct, and shifting all exponents up by $\lceil C'n\rceil$ just rescales the uniform frequency. The choices of $U$ and rotations cost $o(S)$ in the logarithm. By (1) and (2), with probability tending to one the conditional mass at the realized output is at most $`p^{-1}\exp(s|C_*|+\epsilon S/4)`$. Multiplication proves the exceptional probability tends to zero. The normalized error is bounded, giving convergence in mean.

In particular for common unshifted centers $X(Y)=t\Omega+o(1)$ in probability. More generally (10) tests every fixed nonconstant character of the tuple

~~~math
            \big(\overline{\omega(b_j)}
                         \chi_{b_j}(g_{i+d_j})\big)_{j=1}^m .
~~~

Thus for any fixed continuous function on the $m$-torus its sum over $U$, divided by $n$, differs by $o(1)$ in mean uniformly over this family from the same normalized sum of model expectations. At site $i$ use coordinate one whenever $`i+d_j\in A_j`$ and independent Haar coordinates elsewhere. This follows by uniform trigonometric approximation. The estimate concerns one site per input frequency.
