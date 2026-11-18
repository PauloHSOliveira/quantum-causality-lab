# Contrato de API — Sprint 1 (v0.1.0a1)

**Referência normativa:** `QCL-MATH-001/v0.2.1`; todos os operadores de Choi mantêm a ordem `input⊗output` e não são normalizados por `d`.

## Representações de canais

O módulo `qclab.representations` exporta `pauli_transfer_matrix(Choi)`, `density_from_bloch(r)`, `bloch_from_density(rho)`, `bloch_action(Choi,r)` e `unitary_from_axis_angle(axis,angle)`.

A PTM é real e definida por

\[
T_{ij} = \frac12 \operatorname{Tr}(\sigma_i\,\mathcal E(\sigma_j)),\quad i,j\in\{0,1,2,3\},\quad (\sigma_0,\sigma_1,\sigma_2,\sigma_3)=(I,X,Y,Z).
\]

Para canais CPTP, o primeiro vetor-linha é `(1,0,0,0)`, e sua ação sobre Bloch é `r' = T[1:,0] + T[1:,1:] @ r`. Para a família prometida `A_eta,U`, `r'=(1-eta)R(U)r`. A translação `T[1:,0]` **não** é necessariamente zero para canais não unitais: o teste de amortecimento de amplitude demonstra isso.

`matrix_to_hermitian_coordinates` utiliza uma base Hermitiana ortonormal e determinística, identidade normalizada, geradores diagonais e pares simétricos/antissimétricos. O retorno é real. `hermitian_coordinates_to_matrix` é a inversa numérica declarada. Não presumir que essas coordenadas sejam coordenadas físicas de Bloch de dimensões superiores.

## Tensores com rótulos

`LabeledOperator(data, labels, dimensions)` exige metadados explícitos; `permute_labeled_axes(op,order)` permuta simultaneamente eixos de ket e bra; `partial_trace(op,trace_labels)` contrai apenas sistemas explicitamente nomeados. Essa é a operação de traço parcial para operadores de espaços compostos, não a fórmula geral do *link product* multi-slot. A API mantém rastreabilidade para impedir permutações físicas silenciosas.

## Supercanais — escopo

`superchannel_apply(pre,unknown,post)` representa apenas `post ∘ unknown ∘ pre`, sem memória auxiliar persistente.

`simulate_switch_with_known_channel(unknown,known)` realiza a seguinte construção: a dilatação unitária de **known** é aplicada controladamente antes de **unknown** no ramo `|1>`, e depois de **unknown** no ramo `|0>`. O mesmo ambiente começa em `|0>` em ambos os ramos e só é traçado na saída. A identidade dos operadores de Kraus é

\[
W_{ij}=|0\rangle\langle0|\otimes B_j A_i + |1\rangle\langle1|\otimes A_i B_j.
\]

A construção requer acesso à implementação coerentemente controlável de **known**. Não é um simulador universal com duas caixas-pretas desconhecidas. Seu uso não deve ser rotulado QC-CC(2,2) para QCS-01 sem estabelecer o contrato de recursos correspondente.

## Distância diamante

`half_diamond_unitary_vs_depolarizing(d)` retorna a referência analítica `1 - 1/d**2` para o canal unitário versus despolarizante em dimensão `d`.

`diamond_distance_half(a,b,solver='CLARABEL')` exige extra opcional `[sdp]`. Resolve uma formulação numérica via CVXPY para a diferença de canais CPTP. A resposta usa `DiamondEstimate.evidence='UNVERIFIED_NUMERIC'` independentemente do estado do solver; nenhum certificado PSD/dual intervalar é gerado. **Não** reutilizar o valor como limite inferior rigoroso QCS-01.

## Testes e evidências

- Choi/Kraus: equivalência de mapa inclusive com canais qutrit e referências emaranhadas por igualdade de Choi.
- PTM/Bloch: casos unitários, não unitais, ruído, fase global e rotação SU(2).
- Stinespring: saída Choi igual à do quantum switch para B conhecido (incluindo despolarizante e amortecimento), mesmo com referência.
- Tensores: rótulos preservados em permutações/traços parciais, rejeição de eixos ou dimensões ambíguos.
- Coprimalidade: denominadores exatos invertíveis em `F_11` e `F_101`.
- *Não coberto:* QC-CC geral, norma diamante com certificado dual independente, comparação MATLAB e UI 3D.
