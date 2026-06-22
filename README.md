# FHP - курсовая работа

Клеточный автомат **FHP** для моделирования двумерного потока несжимаемой жидкости.

Чтобы проверить, что модель считает физику правильно, я сравниваю её с эталонным
бенчмарком **Turek–Schäfer (Re = 100)**, посчитанным в **OpenFOAM**. По числу Струхаля сходимость в
пределах ~10%.

Есть браузерный редактор препятствий: рисуешь форму, жмёшь «Запустить», сервер сам
компилирует `CA.cpp` под нужный размер, гоняет симуляцию и возвращает картинки.
Каждый запуск складывается в отдельную папку с временной меткой, так что историю
прогонов можно сравнивать.

---

## Структура проекта

```
D:\University\Course\
├── README.md
├── run.bat
├── run.sh
├── Dockerfile          ← образ со всем тулчейном: на хосте нужен только Docker
├── .dockerignore
│
├── src/                ← исходники + редактор препятствий
│   ├── README.md       ← разбор каждого файла и флагов сборки
│   ├── CA.cpp          ← сам симулятор FHP
│   ├── obstacle_editor.html
│   ├── run_pipeline.py
│   ├── main.py         ← рисует поля скоростей, завихренность и профиль
│   ├── verify.py
│   ├── compare_st.py
│   ├── g.py
│   ├── Visual.py
│   └── config.txt
│
├── runs/
│   └── 2026-05-11_HH-MM-SS_W512xH128_s8000/
│       ├── wall.csv            ← препятствие из редактора
│       ├── CA.exe
│       ├── simulation_meta.txt ← параметры запуска
│       ├── liquid_poiseuille_profile.csv ← 1D u_x(y)
│       ├── vector_field.csv    ← усреднённое по времени 2D поле
│       ├── vector_field_snapshot.csv  ← мгновенное поле
│       ├── probe_uy.csv        ← временной ряд u_y за цилиндром
│       ├── viscosity.txt
│       └── *.png               ← готовые картинки
│
├── reference/
│   └── openfoam/       ← эталон в OpenFOAM
│       ├── 0.orig/, constant/, system/   ← кейс OpenFOAM
│       ├── analyze.py            ← вытаскивает St, Cd из forces.dat
│       ├── paraview_render.py    ← рэндер картинок через pvbatch
│       └── *.png
│
└── archive/            ← старые артефакты и бинарники прошлых версий
```

---

## Как запустить

### Способ 1: двойной клик по `run.bat`

Просто дважды кликнуть по [run.bat]. Откроется окно с логами сервера и
браузер на `http://127.0.0.1:8765/`. Остановить - Ctrl+C в окне.

На macOS / Linux / Git Bash то же самое делает `./run.sh` или `bash run.sh`.

### Способ 2: из командной строки

```powershell
cd D:\University\Course
python src/run_pipeline.py
```

Дальше в браузере:

1. Указать размеры сетки (WIDTH × HEIGHT).
2. Нарисовать стенки канала кнопкой «Канал», добавить препятствие (круг / прямоугольник / кисть)
   или выбрать готовый пресет.
3. Задать число шагов (8000 - быстрый превью) и Body force (0.0012 - калиброванное).
4. Нажать «Запустить симуляцию ▶». Ждать от ~30 секунд до нескольких минут.
5. На той же странице появятся картинки: мгновенное поле, усреднённое поле, профиль u_x(y).

Каждый запуск создаёт папку в `runs/`.

### Способ 3: вручную, без UI

```powershell
cd D:\University\Course\src
g++ -std=c++17 -O2 -DCOLLISION_MODE=1 CA.cpp -o CA.exe
./CA.exe
python main.py
```

Выходные файлы лягут рядом с `CA.exe`.

### Способ 4: эталон OpenFOAM

```powershell
cd D:\University\Course\reference\openfoam
docker run --rm --user 1000:1000 --entrypoint bash `
    -v "${PWD}:/case" opencfd/openfoam-default:latest `
    -c "cd /case && source /usr/lib/openfoam/openfoam2512/etc/bashrc && blockMesh && snappyHexMesh -overwrite && pimpleFoam"
python analyze.py
& "C:\Program Files\ParaView 6.1.0\bin\pvbatch.exe" paraview_render.py
```

### Способ 5: через Docker
```bash
docker build -t fhp .
docker run --rm -p 8765:8765 fhp
# открыть http://127.0.0.1:8765/
```

Чтобы история прогонов сохранялась на хосте, смонтировать `runs/` как volume:

```bash
docker run --rm -p 8765:8765 -v "$PWD/runs:/app/runs" fhp
```

В образ кладётся только `src/`; `runs/`, `archive/`, `reference/` исключены через
`.dockerignore`. Интернет нужен только при `docker build`. Готовый образ можно
перенести офлайн: `docker save fhp | gzip > fhp.tar.gz`, потом `docker load < fhp.tar.gz`.

---

## Что было сделано

1. **Сверка с Wolf-Gladrow.** Реализованы два оператора столкновений: канонический
   XOR из книги Wolf-Gladrow и мой подход
   через «классы эквивалентности». Переключаются флагом `COLLISION_MODE`.

2. **Тест сохранения массы и импульса.** Флаг `MASS_MOMENTUM_TEST=1` отключает стены
   и body force, включает периодику по обеим осям и проверяет, что суммарные mass,
   p_x, p_y строго постоянны за 10 000 шагов.

3. **Замер вязкости из профиля.** В `viscosity.txt` пишется измеренная ν и
   теоретическая формула Wolf-Gladrow: ν(d) = 1 / [28 d (1−d) (1 − 8d(1−d)/7)] − 1/8 ≈ 0.10
   при d = 0.3. Это к вопросу "а где у вас явные члены вязкости, на предзащите, короче вот они": в LGCA вязкость
   возникает из микроскопических столкновений и меряется численно.

4. **Дорожка вихрей Кармана.** Обтекание цилиндра в канале с body-force. Снимок поля
   в коротком временном окне показывает классическую дорожку чередующихся вихрей.

5. **Эталон OpenFOAM Turek-Schäfer (Re=100).** Поставлен через Docker, посчитан
   pimpleFoam-ом, отрисован в ParaView. Получилось St = 0.300,
   Cd = 3.07, C_L amp = 0.80.

6. **Калибровка FHP-III.** Перебор `BODY_FORCE_PROB_VAL` сошёлся на 0.0012 при
   WIDTH=512, HEIGHT=128, radius=16 → St = 0.328.

7. **UI для произвольной геометрии.** Canvas-редактор + HTTP-сервер: нарисовал →
   один клик → готовая картинка, каждый прогон сохраняется.

Подробнее про код — в [src/README.md](src/README.md).

---
