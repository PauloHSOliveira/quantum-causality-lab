# Quantum Causality Lab — Sprint 2: prova e certificado da base de 35

**Versão:** `0.2.0a1` · **ID:** `QCL-A5-BASIS-35-v1` · **Escopo:** duas consultas ao mesmo canal qubit ruidoso; `0 ≤ η < 1`. Não certifica viabilidade ou inviabilidade QC-CC.

## 1. Enunciado e espaço vetorial

Para `R ∈ SO(3)` e `t=1−η`, definimos a matriz de transferência de Pauli `v_t(R)=(1,tR_00,...,tR_22)` e a coordenada vetorial ordenada `V_t(R)=v_t(R)⊗v_t(R) ∈ ℝ¹⁰⁰`. A mudança de base entre Pauli e Choi é invertível, portanto a dimensão do span de `V_t` é a mesma dimensão de `span{J_{η,U}^{⊗2}}`. A representação spin 1 e seu produto tensorial contêm as representações irredutíveis spin 0, 1 e 2, de dimensões 1, 3 e 5. Seus coeficientes matriciais formam uma família de dimensão `1²+3²+5²=35`.

O grupo rotacional icosaédrico `G ≅ A5` tem 60 elementos. Restrições a `A5` dos spins 0, 1 e 2 são irreps inequivalentes de dimensões 1, 3 e 5. A ortogonalidade de Schur implica que as 60 amostras geram todo o espaço de dimensão 35.

A verificação computacional constrói as 60 rotações em `Q(√5)` e verifica um menor 35×35 não nulo da matriz 100×60 em `F_11` e `F_101`, com todos os denominadores invertíveis. Em conjunto com o limite superior de representação, isso certifica posto exato 35.

## 2. Escolha canônica congelada

A seleção lexicográfica via pivoteamento em `F_101` coincide com a seleção por eliminação exata em `Q(√5)`; porém tem condicionamento bruto relativamente alto. Geramos uma candidata com QR e pivoteamento numérico no problema `η=0`, depois **congelamos os 35 índices** e a validamos independentemente por menor modular e inversão exata sobre `Q(√5)`. QR é apenas um método de busca de candidata, **não** parte da prova.

Identidade estável: `QCL-A5-BASIS-35-v1`, com ordenação lexicográfica explícita das 60 matrizes e índices zero-based em `evidence/basis-35-manifest.json`. `selection_sha256` é SHA-256 do JSON canônico (chaves ordenadas, sem espaços), formado por `basis_id`, `selection_algorithm`, `rotation_order_sha256`, `coordinate_order`, e `rotation_indices_zero_based_ordered`.

**SHA-256 da seleção:** `87b029c74932768dc4fdaff8a8ceaf6f63e9da42bac8d32691b35572a9d6cd60`.

A seleção é *canônica no âmbito desta versão do projeto*, não matematicamente única e não necessariamente globalmente ótima em condicionamento.

## 3. Certificação exata da transformação

Escolha `35` linhas de coordenadas com menor modular não nulo e forme `M` (35×35). Calcule `M⁻¹` sobre `Q(√5)` por Gauss–Jordan, verificando `M⁻¹ M = I`. Para cada amostra `g ∈ G` calcule `T[:,g] = M⁻¹ V_0(g)[linhas]`, fornecendo `T ∈ Q(√5)^{35×60}`. Verifique **todas** as `100×60=6000` entradas da identidade `V_G = V_basis T`, e não apenas as linhas pivô.

O arquivo `evidence/basis-35-exact-certificate.json` contém `T`, a seleção de linhas, os determinantes modulares e os denominadores. `scripts/verify_sprint2_certificate.py` **não chama o algoritmo de inversão**: reconstrói o certificado serializado e verifica diretamente todas as entradas e os menores. É validação algorítmica local separada, não revisão acadêmica externa.

## 4. Certificado rigoroso para κ₀

A interpolação bandlimited no grupo decorre da ortogonalidade de Schur: para toda rotação `R ∈ SO(3)` e toda função matricial de spins `ℓ∈{0,1,2}`, temos

\[
 f(R) = \sum_{g\in G} c_g(R)\,f(g),\qquad
 c_g(R)=\frac{1+3\chi_1(g^{-1}R)+5\chi_2(g^{-1}R)}{60}.
\]

Aqui `χ_1(Q)=Tr(Q)` e `χ_2(Q)=[Tr(Q)^2+Tr(Q²)]/2−1` na representação espacial real. Da ortogonalidade dos coeficientes matriciais das três irreps restritas ao `A5` segue a identidade **válida para toda rotação contínua**:

\[
\sum_{g\in G}|c_g(R)|^2 = \frac{1^2+3^2+5^2}{60} = \frac{35}{60}.
\]

Como `V_0(R)=Σ_g c_g(R)V_0(g)` e `V_G=V_basis T`, as coordenadas da base selecionada são `α(R)=T c(R)`. Pela desigualdade de Cauchy–Schwarz aplicada a cada linha de `T`, temos

\[
\kappa_0=\sup_{R\in SO(3)}\sum_{i=1}^{35}|\alpha_i(R)|
\le\sqrt{\frac{35}{60}}\sum_{i=1}^{35}\sqrt{\sum_{g\in G} T_{ig}^{\,2}}.
\]

As entradas de `T` são reais e exatas em `Q(√5)`. O lado direito é limitado por racionais usando `2236067977/10⁹ < √5 < 2236067978/10⁹`, cujo quadrado foi verificado por inteiros, e limites superiores das raízes quadradas via `isqrt`. O certificado produzido é

\[
\boxed{\kappa_0 \le \frac{7822560618488801431}{125000000000000000} < 63.}
\]

**Cuidado:** trata-se de **cota superior rigorosa**, não do valor exato, nem da estimativa numérica de um supremo por amostragem. O limite pode ser frouxo. A validade depende da decomposição em irreps e ortogonalidade de Schur; o verificador local testa exatamente os dados algébricos e limites racionais, e o argumento de representação está documentado aqui.

## 5. Ruído e implicações operacionais

Para `0 ≤ η < 1`, a transformação `L_t(J)=tJ+(1−t)(Tr J/2)J_D` é invertível; assim, as mesmas coordenadas `α_i(R)` expressam os tensores duplicados ruidosos para a mesma seleção. Logo **κ_η=κ₀** nesse intervalo. Em `η=1`, o espaço degenera para dimensão 1, e não se deve aplicar a inversão anterior.

Se um **mesmo** simulador de quatro slots apresentar erro de metade da distância diamante de no máximo `δ` nos 35×35 pares selecionados, a reconstrução e a desigualdade triangular fornecem apenas a **cota condicional**

\[
\epsilon_{\mathrm{universal}}(\mathcal C) \le \min\{1,\kappa_\eta\kappa_\lambda\,\delta\}\le\min\{1,3969\,\delta\},
\]

para `η,λ<1`. Isso **não calcula δ** e não produz resultado sobre o QCS-01 sem um circuito específico. A cota só é informativa quando δ é pequeno o suficiente.

## 6. Diagnóstico de condicionamento (numérico, não certificado matemático)

| η | Greedy modular / exato | Seleção congelada RRQR |
|---:|---:|---:|
| 0 | ~119,80 | ~15,17 |
| 0,5 | ~317,97 | ~42,12 |
| 0,9 | ~7.391,06 | ~1.007,45 |
| 0,99 | ~737.850,87 | ~100.692,46 |

Esses são `cond₂` da matriz de colunas em coordenadas PTM brutas, não valores de `κ_η` nem previsões de erro de SDP. O condicionamento piora ao se aproximar de ruído total, mas a base permanece matematicamente válida para `η<1`.

## 7. Como reproduzir e limitações

```bash
python -m pytest
python scripts/run_sprint0.py
python scripts/run_sprint1.py
python scripts/run_sprint2.py
python scripts/verify_sprint2_certificate.py
```

Não foi executado SDP QCS-01, não há prova de inviabilidade de QC-CC e não foi estabelecida correspondência executada com `linkFAST.m` do baseline acadêmico. S0-P0-05 (Proposição 5) e S0-P0-06 (capacidade real) permanecem bloqueios de etapas posteriores; nenhum deles é mascarado pelas provas exatas desta sprint.
