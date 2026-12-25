# The fourth moment of arbitrary weights on the returning signings

## A test allowing any subfamily on each list

Let $p$ be an odd prime of bit length $n$, and $x$ have order at least $n$ modulo $p$. Put

~~~math
 S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad s=S/n .
~~~

Uniform exponential growth means that $S\ge cn$ at every sufficiently large eligible input for an absolute $c>0$.

For even $m\ge2$ take all ordered lists $`I=(i_1,\ldots,i_m)`$ of positions in $[0,n)$ with repetition. Write

~~~math
 A_I=\left\{\sigma\in\{-1,1\}^m:
       \sum_j\sigma_j=0,\quad \sum_j\sigma_j x^{i_j}=0\bmod p\right\},
       \qquad N_I=|A_I|,\qquad M=\sum_I N_I .
~~~

Use componentwise multiplication of signs. For any nonempty set $A$ of signings define

~~~math
 \begin{aligned}
  E(A)&=\#\{(a,b,c,d)\in A^4:abcd=\mathbf 1\},
  \\ C(A)&=\max_{\varnothing\ne F\subseteq A} E(F)/|F|^2,
  \\ \Lambda(A)&=\max_{\sum_{a\in A} u_a^2=1}
                \sum_{\substack{a,b,c,d\in A\\abcd=\mathbf1}}u_a u_b u_c u_d .
 \end{aligned}
~~~

Use real weights. Give empty sets value zero and omit them in quotients. Put

~~~math
       P_m=\frac1M\sum_I\frac{E(A_I)}{N_I^2},\qquad
       C_m=\frac1M\sum_I C(A_I),\qquad
       B_m=\frac1M\sum_I\Lambda(A_I).
~~~

One may choose the subfamily or the weights separately after seeing every list.

**Theorem.** Under uniform exponential growth all three $`m`$th roots tend to one on every sequence with $m\to\infty$ and $m/n\to0$. If uniform exponential growth fails, take any minimizing inputs on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Then $S\to\infty$ and $S=o(n)$. At $S/m\to a$ we have

~~~math
 \begin{array}{ll}
  a=193/807:
     &\displaystyle \limsup B_m^{1/m}\le 807/1000,\\[3pt]
  a=1/3:
     &\displaystyle \limsup B_m^{1/m}\le e^{1/6}/\sqrt2,\\[3pt]
  0\lt a\le193/1000:
     &\displaystyle \lim P_m^{1/m}=\lim C_m^{1/m}
                          =\lim B_m^{1/m}=e^{-a}.
 \end{array}                                                        \tag{1}
~~~

In particular the following purely finite counting inequality, if proved for some $`m_0`$ and $\delta>0$, would give uniform exponential growth. For every eligible input and all even $`m_0\le m\le\delta n`$, find subfamilies $`F_I\subseteq A_I`$ satisfying

~~~math
      \boxed{\displaystyle
             \sum_{I:F_I\ne\varnothing}\frac{E(F_I)}{|F_I|^2}
                     \ \ge\ (81/100)^m\sum_I N_I .}                 \tag{2}
~~~

Indeed under failure take $m$ the nearest even integer to $807S/193$. The numbers $`m_0,\delta`$ in the converse exist under uniform growth by the sequence criterion with $`F_I=A_I`$. We have not proved (2) unconditionally.

## From weights to counts

For $`N=|A|>0`$,

~~~math
        E(A)/N^2\le C(A)\le\Lambda(A)
              \le\min\{N,(1+\ln N)^2 C(A)\}.                          \tag{3}
~~~

For the first two inequalities take constant normalized weights on the chosen set. For the upper bounds extend $u$ by zero to the whole group of signings. The objective equals $`\|u*u\|_2^2`$ with counting measure and so is at most $`\|u\|_1^2\le N`$ by the triangle inequality. It is also the fourth moment of $`\sum_a u_a\chi(a)`$ over a uniform character $\chi$, by orthogonality. We may replace $u$ by its absolute values. Sort them as $`u_1\ge\cdots\ge u_N\ge u_{N+1}=0`$. Decomposing into indicators of initial segments and using the triangle inequality in the fourth moment norm bounds that norm by

~~~math
 C(A)^{1/4}\sum_{j=1}^N(u_j-u_{j+1})\sqrt j
 \ \le\ C(A)^{1/4}\left(\sum_{j=1}^N(\sqrt j-\sqrt{j-1})^2\right)^{1/2}.
~~~

The sum is at most $1+\ln N$. In particular $`P_m\le C_m\le B_m\le1`$, and $`C_m,B_m`$ agree at exponential scale. The [finite pairing estimate (2)](a-test-using-four-signings-of-the-same-list.md#a-single-probability-in-the-prime-cycle) proves the assertion under uniform growth.

The elementary bounds $E(A)\ge N^2$ and $E(A)\ge N^4/2^m$ give $`P_m^{1/m}\ge1/\sqrt2`$. Summing the second bound and using Cauchy–Schwarz in $I$ also gives $`P_m\ge M/(2n)^m`$.

## A positive contraction

Use a network of depth $L$ with $w=2^L$ wires per level and $g=Lw/2$ gates. Index the wires by bit strings of length $L$. At layer $j$ join each pair differing in bit $j$ to the same pair on the next level. Give every wire at every level a signing in $A$. Each gate requires the product of its four signings to be the identity. Write $`Z_L(A)`$ for the number of legal assignments. We claim

~~~math
                         Z_L(A)\ge\Lambda(A)^g                        \tag{4}
~~~

for $L\ge1$. This lower bound uses the symmetry of the two halves of the network.

Take $A$ nonempty and a nonnegative maximizing unit vector $u$. Put

~~~math
      K_{ab}=\sum_{c,d\in A:abcd=\mathbf1}u_cu_d
            =\sum_{h\in\{-1,1\}^m}u_{ah}u_{bh},\qquad a,b\in A .
~~~

This is a Gram matrix. Stationarity on the real unit sphere gives $Ku=\Lambda(A)u$, since the gradient of the objective is $4Ku$. Nonnegativity poses no boundary problem because $u$ maximizes on the entire sphere. Hence $K\succeq\Lambda(A)uu^{\mathsf T}$ in positive semidefinite order.

Multiply the counts by the product of the weights $u$ on the two outer levels to get a smaller or equal sum $`Z_L^u`$. At depth zero the one wire has both weights and $`Z_0^u=1`$. At positive depth split into the two copies of depth $L-1$ before the last layer. Let $v$ be the vector of sums on one copy for each assignment to its output wires, with only its input weights applied. Contract the last layer with its output weights. By the tensor product order for positive semidefinite matrices,

~~~math
   Z_L^u=v^{\mathsf T}K^{\otimes w/2}v
       \ge \Lambda(A)^{w/2}\langle v,u^{\otimes w/2}\rangle^2
       =\Lambda(A)^{w/2}(Z_{L-1}^u)^2 .
~~~

Induction proves (4).

## The rank cost on each list

Assume failure and use the inputs in (1), with $`0<a\le1`$ fixed. The [return exponent](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) and the central binomial coefficient give

~~~math
                     \ln M=m\ln(2n)-S+o(S).                          \tag{5}
~~~

Fix $L\ge2$ before letting $n$ grow. Sample $I$ proportionally to $`Z_L(A_I)^{1/g}`$ and then choose a uniform assignment counted by $`Z_L(A_I)`$. Call the resulting word $W$. Each of its $m$ letters gives a position and a pattern of $(L+1)w$ scalar signs. The word is exchangeable by permuting the slots together. Write $\mathsf H$ for entropy in nats. The log sum is exactly

~~~math
 \ln\sum_I Z_L(A_I)^{1/g}
    =(1-1/g)\mathsf H(I)+(1/g)\mathsf H(W).                           \tag{6}
~~~

The sum on the left before taking logs is at least $M2^{-m}$ by (3)–(4) and $\Lambda(A)\ge1$ for nonempty $A$. The largest individual weight is at most $2^{m(L+1)w/g}$. Hence $`\mathsf H(W)\ge\mathsf H(I)\ge m\ln n-O_L(S)`$.

Apply the [short block argument (3)](the-threshold-for-intersections-of-zero-subrelation-sums.md#what-a-short-block-costs) to the vector of all the signs. Its total weighted by the powers is identically zero. We detail the hypotheses since the list distribution has changed. The lower entropy bound just proved ensures that the conditional one-letter entropies through a small initial fraction stay between $`\ln n-O_L(1)`$ and $`\ln n+O_L(1)`$ by exchangeability and subadditivity. This is the input to the choice of block there. The subsequent comparison to independent Poisson counts only uses that the sign alphabet is fixed and the total vanishes. No uniform marginal for the first signing is needed.

Given the resulting prefix of $o(S)$ letters let $\nu$ be the next-position distribution. At site $i$ take the set $`U_i`$ of patterns having joint conditional probability with that site at least $\eta/n$, for $\eta\to0$ sufficiently slowly. Let $`r_i`$ be their rational rank and $`h_i=\ln|U_i|`$, with both zero for empty sets. The total discarded probability is $o(1)$ since the alphabet is fixed. Keeping the position distribution and bounding only the conditional sign entropy gives

~~~math
 \begin{aligned}
   \mathsf H(W)&\le m\,\mathbb E\left[\mathsf H(\nu)+\sum_i\nu_i h_i\right]
                       -s\,\mathbb E\sum_i r_i+o_L(S),
   \\ \mathsf H(I)&\le m\,\mathbb E\mathsf H(\nu)+o_L(S).
 \end{aligned}                                                       \tag{7}
~~~

For the second inequality record the full prefix, then use subadditivity. The prefix of length $b$ costs at most $`b\ln n+O_L(b)`$ and $`\mathbb E\mathsf H(\nu)\ge\ln n-O_L(1)`$ by the same one-letter bounds. Here $`o_L`$ is for fixed depth.

## A linear upper bound for the exponential of entropy

For one site write $`D=2r_i/g`$ and $`h=h_i`$. We will use

~~~math
      \exp\left(\frac hg-\frac{7\ln2}{2L}\right)
                       \le \frac{1228+193D}{1000}.                   \tag{8}
~~~

In fact the left side is bounded by each of

~~~math
    2^{D/2},\qquad \sqrt2(7/4)^{(D-1)/4},\qquad
    2(9/14)^{(4-D)/4},\qquad 2 .
~~~

For the first bound project to independent coordinates. The second is the [joint potential estimate (2)](a-joint-potential-on-four-wires-at-the-entropy-threshold.md#a-bound-for-varying-rank-prices). For the third use (1) of the same proof at $x=14/9$. Its five entries satisfy $`B_d(x)\le16 x^{d-4}`$ for $0\le d\le4$ by substitution. The last bound counts the $2^{g+w}$ legal patterns by giving each gate one free output sign. These bounds also hold at empty sites.

Use the first three exponentials respectively on $[0,1]$, $[1,3/2]$, $[3/2,4]$, and the constant beyond $4$. By convexity only the endpoints need checking. The nontrivial comparisons are

~~~math
  \sqrt2\le1421/1000,\qquad
  \max\{\sqrt2(7/4)^{1/8},2(9/14)^{5/8}\}\le3035/2000 ,
~~~

verified by raising to the eighth power. This proves (8).

## Averaging the sites

More generally let $b(D)>0$ be any of the upper bounds on the left of (8), or their minimum. With $`\overline D=n^{-1}\sum_i 2r_i/g`$, equations (4)–(7) give

~~~math
 \frac{\ln B_m}{m}
 \le \frac{7\ln2}{2L}
    +\mathbb E\left[
       \ln\left(\frac1{2n}\sum_i b(2r_i/g)\right)
                +\frac Sm\left(1-\frac{\overline D}2\right)\right]+o_L(1).
                                                                        \tag{9}
~~~

Indeed $`\mathsf H(\nu)+\sum_i\nu_i\ln b(2r_i/g)`$ is at most the log sum of the weights by nonnegative relative entropy. The rank term in (7) uses the unweighted average over sites. Since $D\le4+4/L$, we may replace $S/m$ by $a$.

With (8) the bracket is at most

~~~math
             \ln((1228+193\overline D)/2000)+a(1-\overline D/2).
~~~

At $a=193/807$ the maximum is at $\overline D=2$. For $`0<a\le193/1000`$ use the minimum with $2$ in (8). The maximum is then at $\overline D=4$. Sending $n$ to infinity and then $L$ to infinity proves the corresponding upper bounds in (1). The matching lower bound in the latter range is $`P_m\ge M/(2n)^m`$ with (5).

For $a=1/3$ use [the linear estimate (4)](a-joint-potential-on-four-wires-at-the-entropy-threshold.md#a-linear-bound-after-exponentiating) at $t=3$, namely $b(D)=\sqrt2(1+(D-1)/6)$. The bracket is maximized at $\overline D=1$, proving the remaining bound. These arguments allow lists with atypical signing counts to contribute to the sum. Controlling only the typical list under the law proportional to $`N_I`$ would not give (9).
