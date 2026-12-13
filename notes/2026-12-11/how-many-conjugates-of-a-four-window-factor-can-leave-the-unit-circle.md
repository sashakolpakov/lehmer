# How many conjugates of a four-window factor can leave the unit circle

Fix $`k\ge1`$. Suppose $`\alpha`$ is a nontorsion algebraic unit, $`v\ge1`$, and $`\beta=\alpha^v`$ annihilates a nonzero signed polynomial with support contained in four intervals of $`k`$ consecutive sites each. Write $`\rho(\alpha)`$ for the fraction of conjugates of $`\alpha`$ whose modulus differs from one. There is a constant depending only on $`k`$ such that

```math
                        \ln M(\alpha)\gg_k \rho(\alpha)^{2k+1}.        \tag{1}
```

Thus every such factor with a fixed positive fraction of off-circle conjugates has a uniform Mahler gap, on every common stride. Any sequence from this family with measures tending to one must have a proportion tending to one of its conjugates *exactly* on the circle. The exponent in (1) is not claimed optimal. For Salem numbers the off-circle fraction is only two divided by the degree.

## The reciprocal form and the short-gap degree

Put $`H=\ln M(\beta)`$, $`d=\deg\beta`$. A bounded-arity relation gives $`H\ll_k\ln M(\alpha)`$ on its entire division line, so it suffices to work when both measures are small. Powering does not change the fraction of off-circle roots: every embedding of $`\mathbb Q(\beta)`$ has the same number of extensions to $`\mathbb Q(\alpha)`$. [Bounded-arity division-line comparison](a-bounded-arity-collision-controls-the-degree-at-every-common-stride.md#an-exponent-bound-on-the-entire-rational-division-line).

In this range the native part of the four-window reversal theorem shows that, after dividing by the common short factor, the word is

```math
   W(T)=U_a(T)+\epsilon T^b U_a^*(T),\qquad
          U_a=A(T)+T^a B(T),\qquad b>\deg U_a,\quad a>\deg A.
```

Here $`A,B`$ belong to a fixed finite family of nonzero integral polynomials of degrees less than $`k`$, with nonzero constant terms; $`P^*(T)=T^{\deg P}P(1/T)`$. Indeed the proved primitive identity is $`F_0=\epsilon X^jYZ F_0^\iota`$, which matches the first two coefficient profiles with the reverse of the last two. Its proof after marking uses only that $`\beta=\alpha^v`$ is reciprocal and that $`\ln M(\alpha)`$ is small, so it applies natively. Fewer than four occupied groups, or a vanishing proper group subsum, would give a three-window gap; a root of the removed fixed factor also gives a gap. [Four-window coefficient matching](the-exact-reversal-forced-by-four-short-blocks-in-a-slow-binary-collision.md#recovering-the-profiles-from-autocorrelation) · [Three-window division lines](what-one-binary-collision-in-three-short-intervals-forces.md#returning-to-the-original-finite-group-sum).

We use $`d\gg_k a`$. Here are the details that extend the three-window degree proof to an isolated end of a four-window word. Work with the original signed word and reverse it, isolating the first $`k`$-site profile at the top after reversal. Its gap is $`G=a-O(k)`$, the total number of signed coefficients is at most $`4k`$, and the measure of the reciprocal unit root is bounded in terms of $`k`$. A root of the isolated profile gives the fixed-factor alternative already excluded. When $`G=O_k(1)`$, $`d\ge1`$ suffices. Otherwise, at an exterior conjugate $`z`$, the end-profile equation is $`|z|^G|D(z)|\le4k`$. The norm of the nonzero end-profile value gives $`G\ln|z|\le d\ln(4k)+kH`$. If any conjugate lies outside the fixed thin annulus for this finite set of end profiles, this proves $`d\gg_k G`$. With all exterior conjugates in the annulus, write the minimal polynomial as $`g(T^q)`$ with largest power of two $`q`$. For $`q\le k`$, the three-window cut-tree proof uses only the displayed bounds at this isolated end, hence gives $`d\gg_k G-O_k(1)`$. For $`q>k`$ take a residue class modulo $`q`$ containing any term of the end profile. All rotations of the marked root by $`q`$th roots of unity are also roots, so this residue separately vanishes at the $`q`$th power after trimming. Its highest coefficient is a single signed term, separated by at least $`G/q`$ sites from any lower term. At the conjugate of the $`q`$th power with largest modulus its equation implies $`R^{G/q}\le4k`$. The Schinzel–Zassenhaus house bound gives $`\ln R\gg q/d`$. This proves $`d\gg_k a`$ in all cases. [End-profile norm, squaring and cut tree](what-one-binary-collision-in-three-short-intervals-forces.md#choosing-an-isolated-end) · [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545).

The sparse-factor inequality on the original signed word of degree $`O_k(a+b)`$ now gives $`H\gg_k d/(a+b)\gg_k a/b`$. In particular $`b/a\gg_k 1/H`$ at a small measure. If $`|A|=|B|`$ identically on the circle, the dominant-profile theorem gives a gap. Its proof only needs fixed integral profiles, a monic unit host and bounded coefficients, so it applies after the common factor has been divided out. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) · [Dominant end-profile theorem](when-reflected-binary-collisions-have-a-dominant-end-profile.md).

## Radial movement forces an angular restriction

The real trigonometric polynomial $`D(\theta)=|A(e^{i\theta})|^2-|B(e^{i\theta})|^2`$ is now nonzero of degree less than $`k`$. Fix $`0<\eta<1`$. The set $`E_\eta=\{\theta:|D(\theta)|\le\eta\}`$ is a union of $`O_k(1)`$ arcs of total length $`O_k(\eta^{1/(2k)})`$. Indeed multiplication by a monomial turns $`D`$ into an ordinary polynomial of degree at most $`2(k-1)`$. Near each circle zero its order is at most that degree and its modulus is bounded below by a positive constant times the corresponding power of the angular distance. Away from these finitely many zeros the modulus has a positive minimum. Constants are uniform over the finite family of profiles. A nonzero constant $`D`$ is covered by reducing the range of $`\eta`$.

Outside $`E_\eta`$ both $`|U_a(e^{i\theta})|`$ and $`|U_a^*(e^{i\theta})|`$ are at least $`c_k\eta`$, by the reverse triangle inequality, bounded coefficient norms and equality of their moduli on the unit circle. On the radial segment $`z=e^{t+i\theta}`$ with $`|t|\le c'_k\eta/a`$, the two polynomials have $`t`$-derivatives $`O_k(a)`$: their bounded coefficient lengths and degrees $`a+O_k(1)`$ give this directly. Choosing $`c'_k`$ small preserves lower bounds $`c_k\eta/2`$ on the whole segment. Their log-modulus derivatives are $`O_k(a/\eta)`$. At a root of $`W`$ in this segment with $`t\ne0`$,

```math
       b|t|=\big|\ln|U_a(z)|-\ln|U_a^*(z)|\big|
                                       \ll_k (a/\eta)|t|.
```

Thus if $`b/a>C_k/\eta`$, every off-circle root outside $`E_\eta`$ has $`|\ln|z||>c'_k\eta/a`$. Since $`\sum_\sigma |\ln|\sigma\beta||=2H`$, the fraction of these roots is $`O_k(aH/(d\eta))=O_k(H/\eta)`$.

## Counting the conjugates in the remaining arcs

For a bounded-measure monic irreducible unit polynomial of degree $`d`$, the angular discrepancy of all its conjugates is $`O_k(\ln(2d)/\sqrt d)`$. To see this, write $`z_j=e^{\ell_j+i\theta_j}`$, and fold to $`c_j=e^{-|\ell_j|+i\theta_j}`$. The folded discriminant bound at radius one gives $`\sum_{m\le d}|\sum_j c_j^m|^2/m\ll_k d\ln(2d)`$. Also $`|\sum_j(e^{im\theta_j}-c_j^m)|\le m\sum_j |\ell_j|=2mH`$. Apply the Erdős–Turán discrepancy inequality with truncation $`\lfloor\sqrt d\rfloor`$. Cauchy–Schwarz on the folded powers gives $`O_k(\ln(2d)/\sqrt d)`$ and the second error contributes $`O_k(1/\sqrt d)`$. [Folded discriminant inequality (A)](bounded-mahler-polynomial-count-for-the-prime-stride-proof.md#fold-the-roots-outside-a-variable-circle) · [Erdős–Turán discrepancy inequality, Lemma 1](https://www.sciencedirect.com/science/article/abs/pii/S0022247X24004256).

Taking $`\eta=H^{2k/(2k+1)}`$ ensures $`b/a>C_k/\eta`$ at small $`H`$. The arc estimate, discrepancy and radial count give

```math
        \rho(\beta)\ll_k \eta^{1/(2k)}
                    +\frac{\ln(2d)}{\sqrt d}+\frac H\eta
          \ll_k H^{1/(2k+1)} .
```

In the final inequality, Dobrowolski's lower bound $`H\gg (\ln\ln(16+d)/\ln(16+d))^3`$ absorbs the discrepancy error, including bounded degrees by adjusting constants. Together with $`H\ll_k\ln M(\alpha)`$ this proves (1). [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401).

## The positive real root required by a Salem factor

For a sequence of positive Salem factors $`\beta`$ of the displayed four-window form with $`H=\ln\beta\to0`$, put $`t=1/\beta`$. Pass to fixed profiles, which is possible by their finiteness. Necessarily $`a\to\infty`$ and $`b/a\to\infty`$. For the first assertion, fixing $`a`$ leaves a fixed-curve family with a uniform gap. The second follows from $`a/b\ll_k H`$. The profiles $`A,B`$ cannot both vanish at one since then all four profiles, including the reflected copies, would share $`T-1`$ after their common factor had already been removed.

Every subsequential limit $`q`$ of $`t^a`$ belongs to $`[0,1]`$. The endpoint $`q=1`$ is impossible. If $`A(1)+B(1)\ne0`$ and $`t^a\to1`$, the two functions $`U_a`$ and $`U_a^*`$ at one have modulus at least a fixed positive constant. Their log-modulus derivatives along the real segment from $`t`$ to one are $`O_k(a)`$, since the polynomials have bounded coefficient lengths and $`a|\ln t|\to0`$. The root equation and equality of moduli at one would force $`b=O_k(a)`$. If $`A(1)+B(1)=0`$, then $`B(1)\ne0`$. Divide $`U_a`$ by $`T-1`$ to obtain $`P_a`$. Its coefficients are partial sums of the coefficients of $`U_a`$, so are bounded by $`O_k(1)`$. Also $`|P_a(1)|=|U_a'(1)|=|a B(1)+O_k(1)|\gg_k a`$. Both $`P_a`$ and its reverse have derivatives $`O_k(a^2)`$ on the real segment. Its length is $`o(1/a)`$, so both log-modulus derivatives are again $`O_k(a)`$. Dividing the full word by $`T-1`$ leaves $`P_a-\epsilon T^bP_a^*`$, giving the same contradiction.

Thus $`q<1`$ and $`t^b\to0`$. Since $`U_a^*(t)`$ stays bounded and $`t\to1`$, the root equation gives $`A(1)+qB(1)=0`$, so $`B(1)\ne0`$ and the whole sequence $`t^a`$ has the unique limit $`q=-A(1)/B(1)`$. If $`A(1)\ne0`$ the necessary and quantitative condition is

```math
                 0<-A(1)/B(1)<1,\qquad
                 a\ln\beta\longrightarrow-\ln\big(-A(1)/B(1)\big).
```

If $`A(1)=0`$, write $`m\ge1`$ for the multiplicity and $`c=|A^{(m)}(1)/(m! B(1))|`$. Here $`t^a\to0`$, and $`t^{b-a}\to0`$ makes the reflected term $`o(t^a)`$. Consequently $`(-1)^m A^{(m)}(1)`$ and $`B(1)`$ must have opposite signs, and $`t^a=c(1-t)^m(1+o(1))`$. With $`u=a\ln\beta`$ this reads $`u+m\ln u=m\ln a-\ln c+o(1)`$, giving

```math
       a\ln\beta=m\ln a-m\ln\ln a-m\ln m-\ln c+o(1).
```

Any fixed pair of profiles violating both alternatives gives a uniform gap for its positive Salem factors, and (4) of the division-line comparison transfers this gap to their radicals. The two asymptotic conditions are necessary; existence of a Salem factor in either surviving regime remains open. For signed trinomial seeds there are more precise mass and real-root estimates. [Six-term real-root theorem](../../solved-conjectures/research/lehmer-mahler-measure/the-real-exterior-root-in-a-six-term-salem-factor.md).
