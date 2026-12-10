# Wild Goppa Code Decoder over Prime Fields

Peterson 系列の復号実験を含む、素体上の Goppa 符号の C プログラムです。

## ビルド（POSIX / Linux）

```sh
gcc -O3 -std=c99 -Wall -Wextra fujiyama.c csprng.c -lm -o wild_goppa
```

実行:

```sh
./wild_goppa
```

## 乱数生成

このブランチでは、実行コード中の `rand()` / `srand()` を除去し、`csprng.c` に集約しました。

- POSIX の `/dev/urandom` から乱数を取得します。
- 範囲指定には棄却サンプリングを使い、剰余バイアスを避けます。
- 乱数源を開けない、または読み出せない場合は処理を継続せずエラー終了します。
- `csprng_init()` を使用前に一度呼び、終了時に `csprng_close()` を呼びます。
- `xor128()` は互換性のため名前を残していますが、CSPRNG から直接値を返すラッパーです。

この実装は POSIX 環境向けです。Windows や組み込み RTOS では、その環境の暗号学的乱数 API に合わせたバックエンドが別途必要です。時刻や `rand()` を代替シードにするフォールバックは設けていません。

## 注意

CSPRNG 化は乱数源の改善であり、復号アルゴリズム全体の正しさや符号の安全性を証明するものではありません。既存の復号処理・算術処理には別途検証が必要です。
