# 런던 시간별 → 일별 변환 계획안

`data/preprocess/london_merged.csv`(시간별)를 `data/preprocess/london_daily.csv`(일별)로 변환하는 계획입니다. 원본 `london_merged.csv`는 수정하지 않고, 별도 스크립트로 같은 폴더에 새 파일을 생성합니다. 기반 규칙: `01-washington/docs/hourly_to_daily_aggregation_rules.md`.

## 컬럼별 처리 계획

| 컬럼 | 규칙 | 근거 |
|---|---|---|
| `cnt` | sum | 누적/카운트형 (워싱턴 규칙 그대로) |
| `t1`, `t2`, `hum`, `wind_speed` | mean, 반올림 없이 원본 float 유지 | 연속형 환경변수 (워싱턴 규칙 그대로) |
| `season` | 값 그대로 복사 | 원본 기준 그대로 활용. 하루 내 unique=1 사전 검증 통과(730일 전부) |
| `weather_code` | 최빈값(mode) | 원본 기준 그대로 활용. 하루 내 unique=1 비율이 4.1%뿐이라 워싱턴의 `weathersit`과 같은 예외 성격이지만, 대조할 일별 정답 파일이 없어 실측 검증 자체가 불가 — mode를 근사치로 채택하고 검증되지 않은 값임을 명시 |
| `is_holiday` | 값 그대로 복사 | 하루 내 unique=1 사전 검증 통과 |
| `is_weekend` | 값 그대로 복사 | 하루 내 unique=1 사전 검증 통과 |

## 새로 만드는 컬럼

| 컬럼 | 생성 방법 |
|---|---|
| `n_observed_hours` | 날짜별 실제 시간별 레코드 수 (하루에 몇 시간이 기록됐는지) |
| `yr`, `mnth`, `weekday` | `timestamp`에서 추출. `weekday`는 워싱턴 `day.csv`와 동일하게 0=일요일~6=토요일로 인코딩 |
| `workingday` | `is_holiday==0 and is_weekend==0`이면 1, 아니면 0 (주말도 휴일도 아닌 날) |

## 만들지 않는 컬럼

- `casual`, `registered`: 런던 원본에 구분 자체가 없어 파생 불가

## 결측 시간 처리

- 하루가 24시간을 다 채우지 못해도 존재하는 레코드만으로 집계(0으로 채우지 않음). 대신 `n_observed_hours`로 표본 크기를 남겨 대표성 판단에 참고

## 검증 절차

- `season`, `is_holiday`, `is_weekend`은 스크립트 실행 시 하루 내 unique=1 여부를 자동 검증하고, 위반 시 에러를 발생시켜 규칙이 깨졌음을 바로 알 수 있게 함
