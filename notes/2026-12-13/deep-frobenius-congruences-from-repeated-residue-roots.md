# A positive fraction from repeated residue roots at one prime

Fix a prime $p$. Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$, and suppose that $\mathbb Q(\alpha^{p^j})=\mathbb Q(\alpha)$ for every $j\ge1$. This includes every Salem number. Put $H=\ln M(P)$, let $m_z$ be the multiplicity of the nonzero geometric root $z$ of $P\bmod p$, and write

```math
 r_p=\#\{z:m_z>0\},\qquad F=\ln d-\frac{1}{d}\ln|\mathrm{disc}(P)|,
 \qquad F_+=\max(F,0).
```

**If a fixed fraction of the degree lies in fibers of multiplicity at least $c(1+F_+)$, then a fixed positive fraction of the original positions has distinct binary sums.** The constants may depend on $p$, $c>0$ and that fraction. The other roots can all be simple. The same conclusion holds whenever $r_p F_+/d$ is bounded by any fixed constant. For example, at $p=2$ the condition $r_2 F_+\le d$ retains at least **one position per 155**, at every width. The simpler sufficient condition $r_2\ln d\le d$ uses only the reduction modulo two and the degree. The following estimate quantifies the number of distinct residues needed as $H$ tends to zero.

```math
 \frac{r_p}{d}F_+\ \ge \left(\frac{1}{4p\ln p}-o_p(1)\right)\bigl(\ln(1/H)\bigr)^2 .
 \tag{1}
```

A previous index estimate gave a lower bound of order $d/\ln d$ on $r_p$ at fixed $p$ and small $H$. We count agreements between every pair of several consecutive Frobenius powers, retaining the local multiplicities through the whole sequence. [Earlier single-power index bound](../../research/lehmer-mahler-measure/ramified-residue-multiplicities-in-prime-power-order-indices.md) · [Earlier dyadic discriminant bound](../2026-12-11/dyadic-resultants-and-the-discriminant-of-the-original-unit.md)

## The discriminant at a chosen multiplicity scale

For any power $q=p^a$, $a\ge0$, and any integer $L\ge2$, put

```math
 A(q)=\frac1d\sum_z m_z\min(m_z,q),\qquad S_L=\frac{p^L-1}{p-1}.
```

Then

```math
 \frac{L^2-1}{3} A(q)\ln p
 \ \le\ F+\ln L +2q S_L H.                                    \tag{2}
```

Embed the splitting field at $p$ and normalize its valuation by $v(p)=1$. A conjugate $x$ of $\alpha$ reducing to $z$ belongs to the local field $K_x=\mathbb Q_p(x)$. Its ramification index $e_x$ is at most $m_z$. Indeed the $e_x$ embeddings of $K_x$ extending any fixed embedding of its maximal unramified subfield have the same residue on $x$, and their distinct images of $x$ are among the roots counted at that residue. The Teichmüller representative $[z]$, the unique root of unity of order prime to $p$ reducing to $z$, belongs to $K_x$ by Hensel's lemma. Thus $u=x/[z]$ satisfies $v(u-1)\ge1/e_x\ge1/m_z$. This argument uses the actual local field and applies even if $\mathbb Z[\alpha]$ is a proper suborder at $p$.

For $q>1$, all intermediate coefficients of $(1+T)^q$ are divisible by $p$. Together with the case $q=1$ this gives $v(u^q-1)\ge t_z=\min(1,q/m_z)$. Raising any $1+w$ to the $`p`$th power increases $v(w)>0$ by at least $\min(1,(p-1)v(w))$. Once $v(w)\ge t_z$ the increment is at least $t_z$. Hence

```math
 v(u^{q p^s}-1)\ge (s+1)t_z \qquad(s\ge0).
```

For $0\le s<L$ let $Q_s$ be the minimal polynomial of $\alpha^{q p^s}$. By the degree hypothesis its roots are all $d$ powers $x^{q p^s}$ without repetitions. For $s<b$ and each $z$, there is a unique $y$ with $y^{p^{b-s}}=z$. One has $m_y=m_z$ because the reduction of $P$ is defined over the prime field. Every one of the $m_z m_y=m_z^2$ pairs above $z,y$ has the same powered Teichmüller representative on both sides. The valuation of the difference of the powered roots is at least $(s+1)t_z$ by the ultrametric inequality. Distinct layers have disjoint root sets since their positive absolute logarithmic heights differ. Multiplying the differences gives

```math
  v_p(\mathrm{Res}(Q_s,Q_b))\ge d(s+1)A(q).
```

Each $\mathbb Z[\alpha^{q p^s}]$ is a suborder of $\mathbb Z[\alpha]$ of full rank. Its discriminant has absolute value at least $|\mathrm{disc}(P)|$. In the discriminant of the product of the $Q_s$, the within-layer factors thus cost nothing relative to $|\mathrm{disc}(P)|^L$, and the cross-resultants occur squared. There are $L-1-s$ pairs of layers starting at $s$, with $\sum_{s=0}^{L-2}(s+1)(L-1-s)=L(L^2-1)/6$.

The product has degree $dL$ and logarithmic measure $q S_L H$. The Vandermonde determinant at its complex roots, with each row bounded by $\sqrt{dL}\max(1,|x|)^{dL-1}$, gives an upper bound of $dL\ln(dL)+2(dL-1)q S_L H$ on its log absolute discriminant. Comparing with the preceding lower bound and dividing by $dL$ proves (2).

## Counting the actual local depths

At the same scale $q$ one can use the depths $w_x=v((x/[z])^q-1)$ themselves. They are finite since $\alpha$ is nontorsion. For each ordered pair above the same residue put $w_{xy}=\min(w_x,w_y)$ and define

```math
 B_0(q)=\frac1d\sum_{\bar x=\bar y}w_{xy},\qquad
 B_1(q)=\frac1d\sum_{\bar x=\bar y}\min(1,(p-1)w_{xy}).
```

With this information the bound becomes

```math
 \left((L-1)B_0(q)+\frac{(L-1)(L-2)}3 B_1(q)\right)\ln p
 \le F+\ln L+2q S_L H .                                           \tag{4}
```

A lift of local Frobenius permutes the conjugates taking residue $z$ to residue $z^p$ and preserves their depths. Thus the depth multisets of the two residue fibers used in each layer pair in (2) agree. After $s$ more powers of $p$, the depth of $x$ has increased by at least $s\min(1,(p-1)w_x)$. The lower bound for a pair in layers $s<b$ is consequently $w_{xy}+s\min(1,(p-1)w_{xy})$ after pairing with the corresponding Frobenius translate of the second fiber. Summing proves (4). Both $B_0(q)$ and $B_1(q)$ are at least $A(q)$. The depth $w_x$ can equally be computed as $v(x^{q(p^g-1)}-1)$ if $z$ has degree $g$ over the prime field. Raising a principal unit to the prime-to-$`p`$ exponent $p^g-1$ preserves its depth.

When $P\bmod p$ is squarefree and $q=1$, the only matched conjugate of $x^p$ is the Frobenius lift of $x$. Its principal unit has depth $w_x$, whereas the $`p`$th power of the principal unit of $x$ has strictly greater depth. Their difference has depth exactly $w_x$. Distinct residues give zero valuation, so $B_0(1)=v_p(\mathrm{Res}(P,Q_1))/d$, where $Q_1$ is the polynomial on the $`p`$th powers, and $B_1(1)=1$. In particular even at a squarefree reduction, $B_0(1)\ge c(1+F_+)$ for fixed $c>0$ forces a uniform positive measure. In (4) choose $L$ with $(L-1)c\ln p>1$ and then increase it until $(L-1)(L-2)(\ln p)/3>\ln L$.

## A numerical lower bound from one depth measurement

Optimizing the number of layers gives an estimate at every multiplicity scale, including when the depth is a vanishing fraction of the discriminant quantity $F_+$. With $B=B_0(q)$ one has

```math
         H\ge \frac{p-1}{2p^4}\frac Bq\exp(-F_+/B).             \tag{5}
```

Indeed $B_1(q)\ge A(q)\ge1$. For $L\ge4$ one has $(L-1)(L-2)\ln p/3\ge\ln L$, with equality at $L=4$, $p=2$, and the left side subsequently grows faster. In (4) this absorbs the logarithmic cost. Set $z=F_+/B$ and $L=\max(4,1+\lceil(z+1)/\ln p\rceil)$. Then $(L-1)\ln p-z\ge1$, and $p^L\le p^4 e^z$ since $p^2\ge4>e$. Substitution gives (5).

At a squarefree reduction modulo two put $T=v_2(\mathrm{Res}(P,P^{[2]}))/d$, where $P^{[2]}$ is monic with roots the squares of the roots of $P$. Here $T=B_0(1)\ge1$ and the degree hypothesis is automatic by injectivity of Frobenius on the distinct residues. In this case (5) gives $H\ge T e^{-F_+/T}/32$. In particular,

```math
           T\ln T\ge F_+
           \quad\Longrightarrow\quad H\ge1/32
           \quad\Longrightarrow\quad D_a\ge a/90,                \tag{6}
```

where $D_a$ is the number of original positions one can select with distinct binary sums. The last step uses the extraction estimate below and $\lceil32\ln3\rceil=36$. More generally any fixed upper bound $K$ on $F_+/T-\ln T$ gives $H\ge e^{-K}/32$. Thus along any sequence of squarefree reductions at two with $H\to0$, the computable quantity $F_+/T-\ln T$ must tend to positive infinity. This test can apply with $T/F_+\to0$.

The test involves only integer polynomials. Write $P(X)=E(X^2)+XO(X^2)$. Then $P^{[2]}(Y)=(-1)^d(E(Y)^2-YO(Y)^2)$. For the degree-ten polynomial $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ the absolute discriminant is $1332031009$ and the valuation of this resultant is $10$. Substitution into (5) gives $H\ge 1332031009^{1/10}/320$.

## From the multiplicities to positions on the original list

Suppose the roots with $m_z\ge c(1+F_+)$ contribute at least $\eta d$ to the total multiplicity, where $0<\eta\le1$. Set $T=\max(1,c(1+F_+))$ and take the largest power $q$ of $p$ with $q\le T$. The contributing roots have $m_z\ge q$, so $A(q)\ge\eta q$ and $F_+/q\le p/c$. It follows from (2) that

```math
 H\ge \frac{\eta (L^2-1)\ln p/3-p/c-\ln L}{2 S_L}.
```

Choosing $L$ large enough makes this a positive constant. It applies even when most of the distinct residue roots are simple.

One gcd gives a sufficient test. Write $D_p=\mathrm{rad}(P\bmod p)$ and $b=\lceil c(1+\ln d)\rceil$. If $\deg\gcd(P\bmod p,D_p^b)\le(1-\eta)d$, the missing degree is $`\sum_z(m_z-b)_+\ge\eta d`$. Thus at least that much degree lies in fibers of multiplicity greater than $b$. Since $F_+\le\ln d$, the positive bound just proved applies. The radical and this gcd are computable over the prime field.

For the bound in terms of $r_p$, choose $q\le d/r_p<pq$. The inequality $m(q-m)_+\le q^2/4$ gives

```math
 A(q)\ge q-\frac{r_p q^2}{4d}\ge\frac34 q.
```

Using $q\ge1$ to bound $(\ln L)/q$ in (2) now gives

```math
 \frac{L^2-1}{4}\ln p\le p\frac{r_p}{d}F_+ +\ln L+2S_L H .
 \tag{3}
```

Taking $L=\lfloor\log_p(1/H)\rfloor$ as $H\to0$ makes $S_L H\le1/(p-1)$ and proves (1). For $p=2$ and $r_p F_+\le d$ take $L=6$. Equation (3) gives $H\ge ((35/4)\ln2-2-\ln6)/126>1/56$, using $\ln2>0.693$ and $\ln6<1.792$. At any width $a$ the all-width extraction bound gives at least $2a/(5\lceil\ln(3)/H\rceil)$ original positions with distinct binary sums. Here $56\ln3<62$, giving $a/155$. On the short list at an admissible prime, all binary equalities agree with those of its marked factor. [Extraction and transfer to the prime list](a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

For an arbitrary marked collision factor one may apply these tests to a polynomial of the same Mahler measure satisfying the degree hypothesis. Partition the conjugates of the marked unit into classes whose pairwise ratios are roots of unity. All classes have the same size $e$ by Galois transitivity. The product $\beta$ in one class is a root of unity times $\alpha^e$. The products from distinct classes have nontorsion ratios, so these are the $d/e$ conjugates of $\beta$, and their powers stay distinct. Its absolute logarithmic height is $e$ times that of $\alpha$. Thus its total logarithmic Mahler measure equals that of the original marked factor. Use the degree, discriminant and residue multiplicities of this new polynomial in (2) and (3). The resulting measure bound gives the asserted positions on the **original list**. For a Salem number every pair of distinct conjugates already has nontorsion ratio, since under an embedding taking one to the Salem number the other has strictly smaller modulus. [Measure-preserving class products](a-degree-cutoff-from-the-confluent-vandermonde-determinant.md#the-arithmetic-lower-bound)

The estimates leave open the case in which $r_p F_+/d$ grows at every fixed prime and the degree is spread over fibers of smaller multiplicity.
