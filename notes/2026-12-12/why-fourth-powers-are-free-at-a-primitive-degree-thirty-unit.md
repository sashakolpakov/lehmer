# Why fourth powers are free at a primitive degree-thirty unit

Let $a$ be the positive root greater than one of
```math
                    P(T)=T^{30}-T^{16}-T^{15}-T^{14}+1 .
```
Every fourth position in its ordinary binary power word is free. A denser periodic choice also works: **all positions congruent to 0, 3 or 7 modulo 11 are free simultaneously, at every width**. Thus its ordinary support exponent is at least $3\ln2/11$. The logarithm of its house is approximately $0.06428$, smaller than this certified rate of approximately $0.18904$. At the explicit prime below, 142 prescribed positions in the first 520 powers give $2^{142}$ distinct residues.

The certificate uses exact factorization over the integers and interval arithmetic for the conjugates. It verifies that $P$ is irreducible, $1.06639<a<1.06640$, and every other root has strictly smaller modulus. Thus every positive power of $a$ still has degree 30. Indeed the fiber multiplicities of the power map on its conjugates all equal the degree of the corresponding field extension, whereas the positive root of largest modulus has singleton fiber. The proof uses the positive root and two complex expanding pairs. Their positive-imaginary representatives are approximately
```math
             z_1=0.968184+0.432920i,\qquad z_2=0.692748+0.774250i .
```
All decisions in the verifier compare rigorous enclosures. [Reproducible certificate](verify_three_expanding_embeddings_at_degree_thirty.py)

## Three expanding directions suffice for every fifth bit

Use the positive root and the first complex pair $w=(a,z_1,\overline{z_1})$. On successive periods of length 15 allow the sites at offsets $0,5,10$. Put $V_{ij}=w_i^{5j}$ for $j=0,1,2$ and $`T=V^{-1}\mathop{\mathrm{diag}}(w_i^{-15})V`$. The absolute row sums of $T$ are less than $0.441,0.423,0.418$ respectively. Suppose a signed difference of two distinct words vanishes and $c$ is its last nonzero three-digit vector. Evaluating at the three conjugates and multiplying by the inverse period and digit matrices gives
```math
             \|c\|_\infty\le\sum_{h\ge1}\|T\|_\infty^h
                       <0.441/(1-0.441)<1 .
```
A nonzero signed digit vector has norm one, a contradiction. This already gives rate $\ln2/5>\ln a$, and in particular includes the three sites $0,5,10$ at period 30.

## A finite prefix test for the denser codes

Work at the three representatives $a,z_1,z_2$; their conjugate equations hold automatically for real digits. Read a supposed nonzero relation from its highest occupied index, changing the overall sign to make the leading digit one. A current prefix has one remainder $v_z$ for each embedding, initially one. Moving down $h$ power positions and appending a signed digit $`e\in\{-1,0,1\}`$ updates it to $z^h v_z+e$.

For positive periodic gaps $g_0,\ldots,g_{l-1}$ with period sum $B$, let the next gap have phase $j$. In order for any continuation to give zero, it is necessary that
```math
   |v_z|\le
      \frac{\sum_{h=1}^{l}|z|^{-\sum_{u=0}^{h-1}g_{(j+u)\bmod l}}}
           {1-|z|^{-B}}
```
at each selected embedding. This follows by bounding the contribution of every remaining allowed digit and summing the geometric periods. A strict violation discards the prefix forever. Every surviving finite prefix in the search is separately certified nonzero.

With constant gap four, the numbers of unresolved prefixes after one to twelve steps are
```math
                3,8,17,23,28,32,32,25,16,6,2,0 .
```
Consequently no finite relation occurs. With gaps $3,4,4$, their cyclic rotations cover every possible phase of the highest occupied position of the indicated period-eleven sites. The search empties at depths $20,17,18$ for the three phases. All remainders, absolute values and tail bounds in these finite trees use 144-bit Arb enclosures. The test proves freeness through every future width.

## One prime with the entire ordinary binary partition preserved

Take $p=427\cdot2^{512}+1$ and the reducing mark
```text
816297648195726376939665311835312732183613693298964855012333049523966987090156084673177626684180743665652444371303510707905950771498173752069795237632539683
```
The verifier checks $3^{(p-1)/2}\equiv-1\bmod p$, so Proth's theorem proves primality. It also checks $P(x)=0\bmod p$ and $x^{427\cdot2^{260}}\ne1\bmod p$, giving order at least $2^{261}$. All 30 root enclosures give $M(P)<4/3$. At $n=\lfloor\log_2p\rfloor=520$, exact integer arithmetic gives
```math
                    520^{30}\,4^{519}\lt p\,3^{519}.
```
The absolute norm of every nonzero signed binary difference is therefore less than $p$, by the product of its embedding bounds $520\max(1,|\sigma a|)^{519}$. A zero reduction of a nonzero difference would force $p$ to divide that norm. The native and reduced binary partitions thus coincide at this full width. The every-fourth code gives 130 free positions, and the period-eleven code gives 142.
