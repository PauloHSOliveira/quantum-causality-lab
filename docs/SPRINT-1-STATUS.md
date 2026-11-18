# Quantum Causality Lab — Sprint 1, marco de implementação inicial

**Versão:** `0.1.0a1`
**Contrato:** `QCL-MATH-001/v0.2.1` (inalterado)
**Status:** Sprint 1 **funcionalmente completa** (núcleo de canais; clarificações de API documentadas na Sprint 2). O fechamento formal depende de revisão externa e verificações cruzadas S0-P0-09; S0-P0-06 é gate de execução antes dos SDPs, não requisito funcional de Sprint 1.

## Escopo realizado

- Operações originais Choi/Kraus, CPTP, composição por produto de ligação e quantum switch foram preservadas.
- Nova API `src/qclab/representations.py`: matriz de transferência de Pauli (PTM), estados e transformações de Bloch inclusive canais não unitais, eixo-ângulo de `SU(2)` e coordenadas Hermitianas canônicas.
- Nova API `src/qclab/tensors.py`: operadores com subsistemas rotulados, permutações e traços parciais; checagem de dimensões e ambiguidades.
- Nova API `src/qclab/superchannels.py`: supercanal serial sem memória e construção de Stinespring que reproduz exatamente o quantum switch de uma entrada **desconhecida** com outra **conhecida**. A dilatação da entrada conhecida pode ser controlada coerentemente. **Não** fornece simulação universal de dois canais desconhecidos.
- Nova API `src/qclab/distances.py`: referência analítica de metade da distância diamante entre um unitário e o despolarizante; SDP numérico de estimação opcional (CVXPY), cujas saídas têm status `UNVERIFIED_NUMERIC`. O backend opcional não é requisito dos testes básicos nem fornece certificado dual rigoroso.
- Testes adicionais: comportamento PTM/Bloch em canais unitários, ruidosos e amortecimento de amplitude; estabilidade por fase global; equivalência do switch completo por Choi; invariância por mistura unitária de operadores de Kraus; suporte a qutrit na construção de Stinespring; rejeição de dimensões e estados inválidos; testes de traço parcial/permutação por rótulos.
- Auditoria da Sprint 0 reforçada: coprimalidade de denominadores de `Q(sqrt(5))` para primos 11 e 101; S0-P0-04 passou para **PARCIAL**, pois o modelo QC-CC completo ainda não existe.

## Aceitação e evidências

- `python -m pytest`: consulte `evidence/sprint1-pytest.xml` para o número e os resultados da última execução local.
- `python scripts/run_sprint1.py`: gera `evidence/sprint1-audit.json` e `evidence/bloch-scene-fixture.json` com hashes dos arquivos-fonte e identificação de evidência.
- Estado visual de referência: rotação em torno do eixo z de 90°, vetor inicial `(1,0,0)` e `eta in {0, .5, 1}`. Dados matemáticos exportáveis para V2 **sem implementação WebGL nesta sprint**.
- CI GitHub Actions permanece **fora do escopo operacional** por indisponibilidade de minutos de execução; testes locais são reproduzíveis.

## Limites e pendências explícitas

1. Ainda não implementamos `QC-CC(2,2)` nem certificação dual rigorosa para QCS-01.
2. Sprint 0 permanece parcialmente aberta: baseline MATLAB, transcrição completa da Proposição 5, inventário do portão de capacidade e fixtures pequenas continuam pendentes.
3. `diamond_distance_half` é um **estimador numérico opcional**, não uma prova; teste de backend é condicional à disponibilidade do CVXPY.
4. Não existe aplicativo 3D nesta entrega. O JSON de Bloch destina-se à etapa V2 após a aceitação da Sprint 1.
5. A seleção final de 35 rotações, a prova canônica e seu hash permanecem na Sprint 2.

## Reproduzir

```bash
python -m pip install -e '.[dev]'
python -m pytest
python scripts/run_sprint0.py
python scripts/run_sprint1.py
# opcional, apenas estimativa numérica de norma diamante:
python -m pip install -e '.[sdp]'
```

Nenhum resultado desta sprint implica que o tempo inexista, que a causalidade seja emergente, ou que o quantum switch de dois canais desconhecidos seja impossível de simular com QC-CC.

## Encaminhamento de pendências herdadas (revisão DeepSeek)

- `S0-P0-09` / `S0-P0-02`: equivalência executada com MATLAB/Octave permanece **pendente**; é bloqueio da Sprint 4 (FO SDP), não da Sprint 2.
- `S0-P0-06`: gate de capacidade real exige blocos PSD, variáveis, equações, RAM de canonicalização e do solver; sem transcrição das restrições os campos permanecem **BLOCKED**, não números inventados. Bloqueia jobs de otimização, não álgebra exata da Sprint 2.
- `S0-P0-05`: caracterização completa QC-CC para quatro slots continua bloqueante antes de qualquer SDP QC-CC.

**Clarificações incorporadas:** ângulo físico SO(3) na API SU(2), PTM restrita a qubits, contagem `unknown=1`, `known oracle=0` com duas posições de dilatação conhecida controlada.
