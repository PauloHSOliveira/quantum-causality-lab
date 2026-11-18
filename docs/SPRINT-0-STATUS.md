# Quantum Causality Lab — Sprint 0: relatório de execução inicial

**Data de execução:** 2026-11-18  
**Versão do protótipo:** `0.0.1`  
**Contrato de referência:** `QCL-MATH-001/v0.2.1`  
**Escopo:** implementação parcial da Sprint 0, **não sua conclusão**.

## 1. Resultado verificado nesta execução

- Suíte automatizada: **39 testes aprovados** (`python -m pytest`). Ver `evidence/pytest.xml`.
- **120 quatérnions unitários** com coeficientes exatos em `Q(sqrt(5))` e **60 rotações SO(3)** únicas após a identificação `q ~ -q`.
- Axiomas do grupo verificados **exatamente** (identidade, inversos, fechamento), além de ortogonalidade, determinante +1 e preservação de 12 vértices de um icosaedro numa orientação equivalente.
- **Posto 35**: certificados explícitos de menores `35×35` não nulos em dois corpos finitos (`F_101` e `F_11`). Uma redução exata de um menor de matrizes sobre `Q(sqrt(5))` com determinante não nulo módulo p implica determinante não nulo no corpo original. O limite superior `≤35` é o resultado teórico da decomposição spin 0/1/2; logo o posto é exatamente 35.
- Choi não normalizada com ordem `input⊗output`, ligação de canais por índice e transposição parcial, aplicação de canais e quantum switch por Kraus.
- Testes de multilinearidade por slot independente e contraexemplo à linearidade após identificar as duas instâncias da mesma caixa-preta.
- Protótipo de circuito com **controle clássico adaptativo** (instrumento de medição e ramificação), **não** uma caracterização SDP geral de QC-CC.
- Validação de uma instância didática de Farkas em cone PSD; **não** constitui certificado QC-CC.

## 2. Estado por tarefa P0

| Item | Estado | Evidência e bloqueio restante |
|---|---|---|
| S0-P0-01 | **PASS protótipo** | `tests/test_channels.py`: identidade, X, Y, Z, H, D, CPTP, aplicação a estados, Choi |
| S0-P0-02 | **PARCIAL** | ligação direta = fórmula transposição parcial = composição por Kraus nos testes; comparação executada com MATLAB externo pendente |
| S0-P0-03 | **PARCIAL** | rótulos são checados pelo módulo `Choi`; quatro slots independentes e diagonal repetida testados; manifesto operacional definitivo ainda não existe |
| S0-P0-04 | **PARCIAL — protótipo testado** | FO e um circuito adaptativo específico testados; não se provou multilinearidade de todos os históricos QC-CC por seu formalismo SDP completo |
| S0-P0-05 | **BLOQUEADO** | transcrição da Proposição 5 de Wechs para quatro slots e fixtures oficiais N=2,3 ainda pendentes |
| S0-P0-06 | **PARCIAL** | inventário denso hipotético em `scripts/estimate_sdp_memory.py`; dimensões reais do QC-CC após transcrição continuam pendentes |
| S0-P0-07 | **PARCIAL** | validador dual testado em fixture PSD de Farkas; adjunto e multiplicadores QC-CC ausentes |
| S0-P0-08 | **PARCIAL** | diagnósticos de condicionamento em `evidence/sprint0-audit.json`; política de precisão/precondicionamento final pendente |
| S0-P0-11 | **PASS protótipo** | 60 rotações exatas; axiomas completos; 2 certificados de menor modular não nulo; posto analítico 35 |
| S0-P0-12 | **PARCIAL** | documento 05 existente e consultado; transcrição completa e mapeamento de equações ainda pendentes |
| S0-P0-09 | **PARCIAL** | comparação conceitual com descrição `linkFAST.m` documentada; reprodução MATLAB e pinagem de commit pendentes |
| S0-P0-10 | **PARCIAL** | decisão documentada de **não incorporar** código GPL-3.0; licença do novo repositório e pinagem definitiva pendentes |

*O estado `PASS protótipo` atesta os testes e a evidência deste pacote, mas não equivale a revisão externa independente nem encerra o item P0 da especificação.*

## 3. Condicionamento exploratório

Os números a seguir foram obtidos com **35 colunas pivô exploratórias**, selecionadas por eliminação em `F_101`, e não com a base definitiva da Sprint 2. `cond_2` da matriz 100×35 em coordenadas brutas de Pauli:

| η | cond₂ aproximado |
|---:|---:|
| 0.0 | 119.8 |
| 0.5 | 318.0 |
| 0.9 | 7,391.1 |
| 0.99 | 737,850.9 |

Isso **não** demonstra crescimento do fator algébrico `κ_η`: para a **mesma seleção** de rotações, os coeficientes exatos de reconstrução são invariantes para η<1. A instabilidade afeta a representação numérica não reescalonada. Não foi produzido limite rigoroso para `κ_0`.

## 4. Custo computacional e limitações

- O espaço de Choi de um comb FO com quatro slots e controle+alvo globais possui Hilbert de dimensão **4096** se todos os fatores forem representados de forma densa, equivalente a uma matriz `4096×4096` (~256 MiB em `complex128`), **antes** das variáveis auxiliares e do solver.
- O inventário hipotético de matrizes por histórico QC-CC supera ~6 GiB em representação ingênua de blocos terminais. **Não é uma contagem validada nem previsão confiável de RAM do solver**: depende da transcrição correta de Proposição 5 e de possíveis reduções de simetria.
- Nenhum SDP do problema QCS-01 foi montado ou resolvido.
- Nenhum limite inferior de erro nem impossibilidade de simulação foi provado.
- Nenhuma interface 3D foi construída, conforme o escopo da Sprint 0.

## 5. Próximo bloco de trabalho

1. Transcrever e validar a **Proposição 5** para quatro slots etiquetados, sem inferir o número de blocos PSD apenas dos 65 históricos.
2. Produzir fixtures pequenas de N=2,3 para combs FO e QC-CC; validar adjuntos e normalização.
3. Mapear as interfaces do *link product* ao arquivo acadêmico `linkFAST.m` em execução independente (se ambiente MATLAB/Octave disponível).
4. Fixar a política de precisão e de fallback numérico, a partir de resíduos/certificados reproduzíveis.
5. Revisão cruzada dos resultados e dos artefatos antes de dar a Sprint 0 como concluída.

## 5.1 Adendo do início da Sprint 1 — auditoria formal ainda pendente

- S0-P0-04 reclassificado para **PARCIAL**: a multilinearidade é testada em fixtures adaptativas específicas, não em todos os blocos do modelo QC-CC da Proposição 5.
- S0-P0-11: as coordenadas de duas cópias em PTM, na instância de teste `eta=1/2`, possuem denominadores em `{1,2,4,8,16,32}`. Todos são invertíveis em `F_11` e `F_101`. Ver `tests/test_sprint1_audit_hardening.py` e `evidence/sprint0-denominator-check.json`.
- Demais bloqueios P0 não foram promovidos a `VERIFIED`. A Sprint 1 desenvolve o núcleo em paralelo, sem encerrar prematuramente a Sprint 0.

## 6. Como reproduzir

```bash
python -m pip install -e '.[dev]'
python -m pytest
python scripts/run_sprint0.py
python scripts/estimate_sdp_memory.py
```

Arquivos: `evidence/sprint0-audit.json`, `evidence/rotations-60-exact.json`, `evidence/pytest.xml`.
