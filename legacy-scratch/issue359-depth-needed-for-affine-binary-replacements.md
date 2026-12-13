# How many affine replacements can produce a positive fraction of independent labels?

Fix $x\in\mathbb F_p^\times$ and a width $N\ge32$. Write $Y_N$ for the number of binary subset sums of $1,x,\ldots,x^{N-1}$ and $h=(\ln Y_N)/N$, so $0<h\le\ln2$. Set $L=\lceil N/4\rceil$, $m=N-L+1$. A starting label is a sum of at most $k\ge1$ signed powers from $[L-1,m-1]$, with repetitions allowed.

Use the actual affine replacements from the [mean-replacement note](issue359-mean-affine-replacements-and-original-binary-growth.md). Namely $M$ is the largest power of two at most $N/2$, and $T_+,T_-$ are the two signs of $(1-T^M)P_M(T)$, where $P_M$ is the Rudin–Shapiro polynomial. A step takes the law of $z_j=x^{a+j}s-t$ for $j$ uniform on one sign class to its law for $j$ uniform on the other. The parameter law for $(a,s,t)$ is identical on both sides of a step and independent of $j$. The input and output at successive steps agree as laws. Each terminal slot may use a different route of at most $R$ steps; any joint coupling of those terminal laws is allowed.

Let $15R\le L-1$, and put $D=k31^R$. Almost surely the number $b$ of positions in a largest dissociated sublist of any $N$ terminal labels satisfies

$$
 \frac{b\ln2}{N}\le
 h\left[\ln(1+D/h)+\left\lceil\log_2(1+\lceil D/h\rceil)\right\rceil\right].
 \tag{1}
$$

The same right side bounds $N^{-1}$ times the logarithm of the number of distinct binary sums of the terminal list.

**Local representation.** Every aligned block of sixteen coefficients in the sign word is one of $P_{16},Q_{16},-P_{16},-Q_{16}$, by $P_{2v}=P_v+T^vQ_v, Q_{2v}=P_v-T^vQ_v$ and $M\ge16$. The first eight signs in both positive words are $P_8=(+,+,+,-,+,+,-,+)$; $Q_8=(+,+,+,-,-,-,+,-)$ supplies the second eight in $P_{16}$, and $-Q_8$ supplies the second eight in $Q_{16}$. Each sixteen-block therefore has an adjacent pair of each sign. For every output index $j$, choose adjacent input indices $u,u+1$ in its block and let $G=(T^{j-u}-1)/(T-1)\in\mathbb Z[T,T^{-1}]$. This is a Laurent polynomial before evaluation, including at $x=1$. Direct subtraction of two affine labels gives

$$
 z_j=G(x)z_{u+1}+(1-G(x))z_u .
$$

All powers occurring in the two Laurent multipliers are in $[-15,15]$, and the sum of their coefficient $\ell^1$ norms is at most $2|j-u|+1\le31$. If the input law is supported on elements admitting a representation with coefficient norm at most $D_0$ and exponents in a fixed interval $J$, then, for almost every parameter triple, every one of its finitely many input indices gives such an element. The identity supplies all its outputs with norm at most $31D_0$ and exponents in $J+[-15,15]$. Induction from the starting law gives norm at most $D$ and exponents in $[L-1-15R,m-1+15R]\subseteq[0,N-1]$. The claim survives mixtures and arbitrary recouplings because it holds on the support of every marginal.

**Counting terminal sums.** Fix one such representation for each label, with integral coefficients $c_{si}$, and let $m_i=\sum_s|c_{si}|$. Then $\sum_i m_i\le ND$. All sums of terminal labels lie in a translate of the image of the integer box $\prod_i[0,m_i]$ on the original powers. On the sites $m_i\le D/h$, writing each coefficient in binary bounds the number of possible images by $Y_N^{\lceil\log_2(1+\lceil D/h\rceil)\rceil}$. If there are $r$ other sites, then $r\le Nh$. Their contribution to the log count is at most $r\ln(1+ND/r)\le Nh\ln(1+D/h)$ by concavity and the monotonicity of $u\ln(1+ND/u)$, with zero contribution if $r=0$. This proves (1) and its support version since a dissociated $b$-sublist has $2^b$ different sums.

For fixed $k$, (1) is $O(h[1+R+\ln(k/h)])$. On a sequence with $h\to0$, a positive lower bound for $\mathbb E b/N$ therefore requires $R\gg1/h$, with the implied constant depending on the target rank fraction. The original mean-replacement estimate gives an error $O(R/\sqrt N)$; combining the two restricts that approach to the range $1/h\ll R=o(\sqrt N)$. A construction achieving positive terminal rank in that range remains open.
