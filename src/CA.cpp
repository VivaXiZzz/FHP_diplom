#include <vector>
#include <cstdint>
#include <random>
#include <fstream>
#include <sstream>
#include <iostream>
#include <filesystem>
#include <map>
#include <tuple>
#include <iomanip>
#include <cmath>
#include <algorithm>

// Режимы компиляции
// COLLISION_MODE:
//   0 = классы эквивалентности по mass, px, py
//   1 = канонический XOR-оператор Wolf-Gladrow
#ifndef COLLISION_MODE
#define COLLISION_MODE 0
#endif

// MASS_MOMENTUM_TEST:
//   0 = нормальная симуляция стены, body force, замер вязкости
//   1 = unit-test: стены и body force отключены, периодика по обеим осям,
#ifndef MASS_MOMENTUM_TEST
#define MASS_MOMENTUM_TEST 0
#endif

// Размер решётки и время моделирования
#ifndef WIDTH_VAL
#define WIDTH_VAL 512
#endif
#ifndef HEIGHT_VAL
#define HEIGHT_VAL 128
#endif
#ifndef STEPS_VAL
#define STEPS_VAL 25000
#endif
#ifndef RELAX_TIME_VAL
#define RELAX_TIME_VAL 6000
#endif
const int WIDTH  = WIDTH_VAL;
const int HEIGHT = HEIGHT_VAL;
const int STEPS  = STEPS_VAL;
const int RELAX_TIME = RELAX_TIME_VAL;

// Влияет на ν: минимум вязкости около d≈0.18, рост к краям
#ifndef INITIAL_DENSITY_VAL
#define INITIAL_DENSITY_VAL 0.3
#endif
const double INITIAL_DENSITY = INITIAL_DENSITY_VAL;

// Геометрия препятствия
#ifndef OBSTACLE_RADIUS_VAL
#define OBSTACLE_RADIUS_VAL (HEIGHT/8)
#endif
#ifndef OBSTACLE_CX_VAL
#define OBSTACLE_CX_VAL (WIDTH/4)
#endif
#ifndef OBSTACLE_CY_VAL
#define OBSTACLE_CY_VAL (HEIGHT/2)
#endif

// Body force
// 0.0012 - калиброванное значение для канала 512×128 c r=16: даёт St≈0.33
#ifndef BODY_FORCE_PROB_VAL
#define BODY_FORCE_PROB_VAL 0.0012
#endif
const double BODY_FORCE_PROB = BODY_FORCE_PROB_VAL;

#ifndef WALL_CSV_PATH
#define WALL_CSV_PATH "wall.csv"
#endif

// Флаг для включения/отключения препятствия
#ifndef ENABLE_OBSTACLE
#define ENABLE_OBSTACLE 1
#endif

using Cell = uint8_t;

const Cell MASK[7] = { 1<<0, 1<<1, 1<<2, 1<<3, 1<<4, 1<<5, 1<<6 };
const Cell WALL_MASK = 0x80;

// Попытаться загрузить произвольную геометрию препятствия из CSV
bool loadWallsFromCSV(const std::string& path,
                     std::vector<Cell>& grid,
                     int W, int H) {
    std::ifstream f(path);
    if (!f) return false;
    int n_walls = 0;
    std::string line;
    int y = 0;
    while (std::getline(f, line) && y < H) {
        if (line.empty() || line[0] == '#') continue;
        std::stringstream ss(line);
        std::string cell;
        int x = 0;
        while (std::getline(ss, cell, ',') && x < W) {
            // trim
            while (!cell.empty() && (cell.back() == ' '
                                     || cell.back() == '\r'
                                     || cell.back() == '\n')) cell.pop_back();
            if (cell == "1") {
                grid[y * W + x] |= WALL_MASK;
                ++n_walls;
            }
            ++x;
        }
        ++y;
    }
    std::cout << "loadWallsFromCSV: " << path << " -> "
              << n_walls << " wall cells\n";
    return true;
}

const int DX[2][6] = {
    { 1,  0, -1, -1, -1,  0 }, 
    { 1,  1,  0, -1,  0,  1 }  
};
const int DY[2][6] = {
    { 0,  1,  1,  0, -1, -1 },
    { 0,  1,  1,  0, -1, -1 }
};

const int PX[7] = { 2,  1, -1, -2, -1,  1,  0 };
const int PY[7] = { 0,  1,  1,  0, -1, -1,  0 };

const double CX[7] = { 1.0, 0.5, -0.5, -1.0, -0.5, 0.5, 0.0 };
const double CY[7] = { 0.0, 0.866025, 0.866025, 0.0, -0.866025, -0.866025, 0.0 };

std::vector<std::vector<Cell>> build_fhp3_collision_classes() {
    std::vector<std::vector<Cell>> classes(256);
    std::map<std::tuple<int, int, int>, std::vector<Cell>> equivalence_classes;

    for (int i = 0; i < 128; ++i) {
        int mass = 0, px = 0, py = 0;
        for (int d = 0; d < 7; ++d) {
            if (i & MASK[d]) {
                mass++;
                px += PX[d];
                py += PY[d];
            }
        }
        equivalence_classes[{mass, px, py}].push_back(static_cast<Cell>(i));
    }

    for (int i = 0; i < 128; ++i) {
        int mass = 0, px = 0, py = 0;
        for (int d = 0; d < 7; ++d) {
            if (i & MASK[d]) {
                mass++;
                px += PX[d];
                py += PY[d];
            }
        }

        const auto& opts = equivalence_classes[{mass, px, py}];
        classes[i] = opts;
        classes[i + 128] = opts;
    }

    return classes;
}

// канонический XOR-оператор столкновений FHP
// p - случайный бит {0,1} для разрешения неоднозначных исходов
inline Cell collide_xor_fhp3(Cell state, uint8_t p) {
    uint8_t wall = state & WALL_MASK;

    uint8_t f = (state >> 0) & 1u;
    uint8_t a = (state >> 1) & 1u;
    uint8_t b = (state >> 2) & 1u;
    uint8_t c = (state >> 3) & 1u;
    uint8_t d = (state >> 4) & 1u;
    uint8_t e = (state >> 5) & 1u;
    uint8_t r = (state >> 6) & 1u;
    uint8_t np = p ^ 1u;

    // 2частицы
    uint8_t db1 = a & d & (~(b | c | e | f) & 1u);
    uint8_t db2 = b & e & (~(a | c | d | f) & 1u);
    uint8_t db3 = c & f & (~(a | b | d | e) & 1u);

    // 3 частицы
    uint8_t triple = (a ^ b) & (b ^ c) & (c ^ d) & (d ^ e) & (e ^ f);

    // спокойная и движущаяся
    uint8_t ra  = r & a & (~(b | c | d | e | f) & 1u);
    uint8_t rb  = r & b & (~(a | c | d | e | f) & 1u);
    uint8_t rc  = r & c & (~(a | b | d | e | f) & 1u);
    uint8_t rd  = r & d & (~(a | b | c | e | f) & 1u);
    uint8_t re_ = r & e & (~(a | b | c | d | f) & 1u);
    uint8_t rf  = r & f & (~(a | b | c | d | e) & 1u);

    // две движ и спокойная
    uint8_t ra2 = f & b & (~(r | a | c | d | e) & 1u);
    uint8_t rb2 = a & c & (~(r | b | d | e | f) & 1u);
    uint8_t rc2 = b & d & (~(r | a | c | e | f) & 1u);
    uint8_t rd2 = c & e & (~(r | a | b | d | f) & 1u);
    uint8_t re2 = d & f & (~(r | a | b | c | e) & 1u);
    uint8_t rf2 = e & a & (~(r | b | c | d | f) & 1u);

    // 4 частицы
    uint8_t adbe = (a & d) & (b & e) & (~(c | f) & 1u);
    uint8_t adcf = (a & d) & (c & f) & (~(b | e) & 1u);
    uint8_t becf = (b & e) & (c & f) & (~(a | d) & 1u);

    uint8_t chad = (p & adbe) | (np & adcf) | becf;
    uint8_t chbe = (p & becf) | (np & adbe) | adcf;
    uint8_t chcf = (p & adcf) | (np & becf) | adbe;

    // 4 частицы и спокойная
    uint8_t adb = db1 & b & (~(c | e | f) & 1u);
    uint8_t adc = db1 & c & (~(b | e | f) & 1u);
    uint8_t ade = db1 & e & (~(b | c | f) & 1u);
    uint8_t adf = db1 & f & (~(b | c | e) & 1u);
    uint8_t bea = db2 & a & (~(c | d | f) & 1u);
    uint8_t bec = db2 & c & (~(a | d | f) & 1u);
    uint8_t bed = db2 & d & (~(a | c | f) & 1u);
    uint8_t bef = db2 & f & (~(a | c | d) & 1u);
    uint8_t cfa = db3 & a & (~(b | d | e) & 1u);
    uint8_t cfb = db3 & b & (~(a | d | e) & 1u);
    uint8_t cfd = db3 & d & (~(a | b | e) & 1u);
    uint8_t cfe = db3 & e & (~(a | b | d) & 1u);

    uint8_t spchad = (adb | ade | adc | adf) | (bec | bef) | (cfb | cfe);
    uint8_t spchbe = (bea | bec | bed | bef) | (adc | adf) | (cfa | cfd);
    uint8_t spchcf = (cfa | cfb | cfd | cfe) | (adb | ade) | (bea | bed);

    // суммарные маски изменения для каждого направления
    uint8_t cha = (triple | db1 | (p & db2) | (np & db3) | ra  | rb | rf  | ra2 | rb2 | rf2 | spchad | chad) & 1u;
    uint8_t chd = (triple | db1 | (p & db2) | (np & db3) | rd  | rc | re_ | rd2 | rc2 | re2 | spchad | chad) & 1u;
    uint8_t chb = (triple | db2 | (p & db3) | (np & db1) | rb  | ra | rc  | rb2 | ra2 | rc2 | spchbe | chbe) & 1u;
    uint8_t che = (triple | db2 | (p & db3) | (np & db1) | re_ | rd | rf  | re2 | rd2 | rf2 | spchbe | chbe) & 1u;
    uint8_t chc = (triple | db3 | (p & db1) | (np & db2) | rc  | rb | rd  | rc2 | rb2 | rd2 | spchcf | chcf) & 1u;
    uint8_t chf = (triple | db3 | (p & db1) | (np & db2) | rf  | ra | re_ | rf2 | ra2 | re2 | spchcf | chcf) & 1u;
    uint8_t chr = (ra | rb | rc | rd | re_ | rf | ra2 | rb2 | rc2 | rd2 | re2 | rf2) & 1u;

    uint8_t out =
          ((uint8_t)(f ^ chf) << 0)
        | ((uint8_t)(a ^ cha) << 1)
        | ((uint8_t)(b ^ chb) << 2)
        | ((uint8_t)(c ^ chc) << 3)
        | ((uint8_t)(d ^ chd) << 4)
        | ((uint8_t)(e ^ che) << 5)
        | ((uint8_t)(r ^ chr) << 6);
    return wall | out;
}

int main() {
    std::vector<Cell> grid(HEIGHT * WIDTH, 0);
    std::vector<Cell> buffer(HEIGHT * WIDTH, 0);

#if MASS_MOMENTUM_TEST == 0
    // Инициализация стен канала
    for (int x = 0; x < WIDTH; ++x) {
        grid[0 * WIDTH + x] |= WALL_MASK;
        grid[(HEIGHT - 1) * WIDTH + x] |= WALL_MASK;
    }

    // Препятствие. Сначала пробуем загрузить произвольную геометрию
    if (ENABLE_OBSTACLE) {
        bool loaded = loadWallsFromCSV(WALL_CSV_PATH, grid, WIDTH, HEIGHT);
        if (!loaded) {
            std::cout << "wall.csv не найден — рисую круглый цилиндр.\n";
            const int radius = OBSTACLE_RADIUS_VAL;
            const int cx = OBSTACLE_CX_VAL;
            const int cy = OBSTACLE_CY_VAL;

            for (int y = 0; y < HEIGHT; ++y) {
                for (int x = 0; x < WIDTH; ++x) {
                    int dx = x - cx;
                    int dy = y - cy;
                    if (dx * dx + dy * dy <= radius * radius) {
                        int idx = y * WIDTH + x;
                        grid[idx] |= WALL_MASK;
                    }
                }
            }
        }
    }
#endif // MASS_MOMENTUM_TEST == 0

    std::mt19937 rng(42); 
    std::uniform_real_distribution<double> dist_p(0.0, 1.0);

    // Заполнение жидкости
    for (int y = 0; y < HEIGHT; ++y) {
        for (int x = 0; x < WIDTH; ++x) {
            int idx = y * WIDTH + x;
            if (!(grid[idx] & WALL_MASK)) {
                Cell state = 0;
                for(int d = 0; d < 7; ++d) {
                    if(dist_p(rng) < INITIAL_DENSITY) state |= MASK[d];
                }
                grid[idx] = state;
            }
        }
    }

    const auto collision_classes = build_fhp3_collision_classes();

    // Массивы для 1D профиля
    std::vector<double> velocity_profile(HEIGHT, 0.0);
    std::vector<double> density_profile(HEIGHT, 0.0);
    int sample_count = 0;

    // Массивы для временного усреднения 2D поля
    int W = 4; // Размер макроблока
    int macro_width = WIDTH / W;
    int macro_height = HEIGHT / W;
    std::vector<double> macro_ux(macro_width * macro_height, 0.0);
    std::vector<double> macro_uy(macro_width * macro_height, 0.0);
    std::vector<double> macro_rho(macro_width * macro_height, 0.0);

    // Накопитель числа индуцированных body-force
    long long n_flips_total = 0;
    long long body_force_steps = 0;

    // Окно усреднения для мгновенного снимка в конце
    const int SNAPSHOT_AVG_WINDOW = 100;
    std::vector<double> snap_ux(macro_width * macro_height, 0.0);
    std::vector<double> snap_uy(macro_width * macro_height, 0.0);
    std::vector<double> snap_rho(macro_width * macro_height, 0.0);

#if MASS_MOMENTUM_TEST == 1
    std::ofstream cons("conservation.csv");
    cons << "step,mass,px,py\n";
    const int CONSERVATION_DUMP_EVERY = 50;
#endif

    // Зонды для Karman vortex shedding
    std::ofstream probe;
    int probe_cx = OBSTACLE_CX_VAL + 3 * (2 * OBSTACLE_RADIUS_VAL); // 3 диаметра
    int probe_cy = OBSTACLE_CY_VAL;
    const int PROBE_HALF = 2; // окно 5×5
    int upstream_cx = OBSTACLE_CX_VAL / 2;
    int inlet_x_end = OBSTACLE_CX_VAL / 4;
#if MASS_MOMENTUM_TEST == 0
    if (ENABLE_OBSTACLE) {
        probe.open("probe_uy.csv");
        probe << "step,u_y_wake,u_x_wake,u_x_upstream,u_x_inlet_max\n";
    }
#endif

    for (int step = 0; step < STEPS; ++step) {
        if (step % 500 == 0) {
            std::cout << "Интегрирование... Шаг " << step << " / " << STEPS << "\r";
            std::flush(std::cout);
        }

        std::fill(buffer.begin(), buffer.end(), 0);

#if MASS_MOMENTUM_TEST == 0
        // Фаза 0: Массовая сила - детерминированный вариант
        {
            std::vector<int> candidates;
            candidates.reserve(WIDTH * HEIGHT / 4);
            for (int idx = 0; idx < WIDTH * HEIGHT; ++idx) {
                Cell c = grid[idx];
                if (c & WALL_MASK) continue;
                if ((c & MASK[3]) && !(c & MASK[0])) {
                    candidates.push_back(idx);
                }
            }
            int N_flip = static_cast<int>(std::llround(BODY_FORCE_PROB * (double)candidates.size()));
            if (N_flip > (int)candidates.size()) N_flip = (int)candidates.size();

            // Перетасовка нужна, чтобы выбор был пространственно случайным
            std::shuffle(candidates.begin(), candidates.end(), rng);

            for (int k = 0; k < N_flip; ++k) {
                int idx = candidates[k];
                grid[idx] &= ~MASK[3];   // убрать W
                grid[idx] |=  MASK[0];   // добавить E
            }

            if (step > RELAX_TIME) {
                n_flips_total += N_flip;
                body_force_steps++;
            }
        }
#endif // MASS_MOMENTUM_TEST == 0

        // Фаза 1: Распространение частиц
        for (int y = 0; y < HEIGHT; ++y) {
            int parity = y % 2;
            for (int x = 0; x < WIDTH; ++x) {
                int idx = y * WIDTH + x;
                Cell state = grid[idx];
                if (!state) continue;

                // Стены просто копируются на свои места, они не двигаются
                if (state & WALL_MASK) {
                    buffer[idx] |= WALL_MASK;
                    continue;
                }

                for (int d = 0; d < 6; ++d) {
                    if (state & MASK[d]) {
                        int nx = x + DX[parity][d];
                        int ny = y + DY[parity][d];

                        if (nx < 0) nx += WIDTH;
                        else if (nx >= WIDTH) nx -= WIDTH;

#if MASS_MOMENTUM_TEST == 1
                        if (ny < 0) ny += HEIGHT;
                        else if (ny >= HEIGHT) ny -= HEIGHT;
#endif

                        int n_idx = ny * WIDTH + nx;

                        if (grid[n_idx] & WALL_MASK) {
                            buffer[idx] |= MASK[(d + 3) % 6]; // Отскок
                        } else {
                            buffer[n_idx] |= MASK[d]; // Нормальное движение
                        }
                    }
                }
                if (state & MASK[6]) buffer[idx] |= MASK[6];
            }
        }

        // Фаза 2: Столкновения. Переключаемся между режимами через COLLISION_MODE
        for (int y = 0; y < HEIGHT; ++y) {
            for (int x = 0; x < WIDTH; ++x) {
                int idx = y * WIDTH + x;
                if (buffer[idx] & WALL_MASK) continue;

#if COLLISION_MODE == 0
                // классы эквивалентности по mass, px, py
                const auto& opts = collision_classes[buffer[idx]];
                if (!opts.empty()) {
                    std::uniform_int_distribution<int> dist(0, static_cast<int>(opts.size()) - 1);
                    buffer[idx] = opts[dist(rng)];
                }
#else
                uint8_t p = (dist_p(rng) < 0.5) ? 1u : 0u;
                buffer[idx] = collide_xor_fhp3(buffer[idx], p);
#endif
            }
        }

        grid.swap(buffer);

#if MASS_MOMENTUM_TEST == 0
        // Снимаем сигнал u_y/u_x на каждом шаге после релаксации
        if (ENABLE_OBSTACLE && step > RELAX_TIME / 2) {
            double wake_ux = 0.0, wake_uy = 0.0, wake_rho = 0.0;
            for (int dy = -PROBE_HALF; dy <= PROBE_HALF; ++dy) {
                for (int dx = -PROBE_HALF; dx <= PROBE_HALF; ++dx) {
                    int px_ = probe_cx + dx;
                    int py_ = probe_cy + dy;
                    if (px_ < 0 || px_ >= WIDTH || py_ < 0 || py_ >= HEIGHT) continue;
                    Cell c = grid[py_ * WIDTH + px_];
                    if (c & WALL_MASK) continue;
                    for (int d = 0; d < 7; ++d) {
                        if (c & MASK[d]) {
                            wake_rho += 1.0;
                            wake_ux += CX[d];
                            wake_uy += CY[d];
                        }
                    }
                }
            }

            double up_ux = 0.0, up_rho = 0.0;
            for (int dy = -PROBE_HALF; dy <= PROBE_HALF; ++dy) {
                for (int dx = -PROBE_HALF; dx <= PROBE_HALF; ++dx) {
                    int px_ = upstream_cx + dx;
                    int py_ = probe_cy + dy;
                    if (px_ < 0 || px_ >= WIDTH || py_ < 0 || py_ >= HEIGHT) continue;
                    Cell c = grid[py_ * WIDTH + px_];
                    if (c & WALL_MASK) continue;
                    for (int d = 0; d < 7; ++d) {
                        if (c & MASK[d]) {
                            up_rho += 1.0;
                            up_ux += CX[d];
                        }
                    }
                }
            }

            double inlet_max_u = 0.0;
            for (int y = 1; y < HEIGHT - 1; ++y) {
                double row_ux = 0.0, row_rho = 0.0;
                for (int x = 0; x < inlet_x_end; ++x) {
                    Cell c = grid[y * WIDTH + x];
                    if (c & WALL_MASK) continue;
                    for (int d = 0; d < 7; ++d) {
                        if (c & MASK[d]) {
                            row_rho += 1.0;
                            row_ux += CX[d];
                        }
                    }
                }
                if (row_rho > 0.0) {
                    double u = row_ux / row_rho;
                    if (u > inlet_max_u) inlet_max_u = u;
                }
            }

            if (wake_rho > 0.0) {
                probe << step << "," << (wake_uy / wake_rho)
                      << "," << (wake_ux / wake_rho)
                      << "," << (up_rho > 0.0 ? up_ux / up_rho : 0.0)
                      << "," << inlet_max_u << "\n";
            }
        }
#endif

#if MASS_MOMENTUM_TEST == 1
        // Логирование суммарных mass, px, py для проверки сохранения
        if (step % CONSERVATION_DUMP_EVERY == 0) {
            long long mass = 0, sum_px = 0, sum_py = 0;
            for (int idx = 0; idx < WIDTH * HEIGHT; ++idx) {
                Cell c = grid[idx];
                if (c & WALL_MASK) continue;
                for (int d = 0; d < 7; ++d) {
                    if (c & MASK[d]) {
                        mass++;
                        sum_px += PX[d];
                        sum_py += PY[d];
                    }
                }
            }
            cons << step << "," << mass << "," << sum_px << "," << sum_py << "\n";
        }
#endif

        // Фаза 3: Пространственно-временное усреднение макрополей
        if (step > RELAX_TIME) {
            sample_count++;

            // Сбор данных для 1D профиля
            for (int y = 0; y < HEIGHT; ++y) {
                double total_ux = 0.0;
                double total_rho = 0.0;
                int valid_cells = 0;

                for (int x = 0; x < WIDTH; ++x) {
                    int idx = y * WIDTH + x;
                    if (grid[idx] & WALL_MASK) continue;

                    double cell_rho = 0.0;
                    double cell_ux = 0.0;

                    for (int d = 0; d < 7; ++d) {
                        if (grid[idx] & MASK[d]) {
                            cell_rho += 1.0;
                            cell_ux += CX[d];
                        }
                    }

                    total_rho += cell_rho;
                    total_ux += cell_ux;
                    valid_cells++;
                }

                if (valid_cells > 0 && total_rho > 0.0) {
                    velocity_profile[y] += (total_ux / total_rho);
                    density_profile[y] += (total_rho / valid_cells);
                }
            }

            // Сбор данных для 2D векторного поля
            for (int macro_y = 0; macro_y < macro_height; ++macro_y) {
                for (int macro_x = 0; macro_x < macro_width; ++macro_x) {
                    double block_ux = 0.0, block_uy = 0.0, block_rho = 0.0;

                    for (int dy = 0; dy < W; ++dy) {
                        for (int dx = 0; dx < W; ++dx) {
                            int actual_y = macro_y * W + dy;
                            int actual_x = macro_x * W + dx;
                            Cell c = grid[actual_y * WIDTH + actual_x];

                            if (c & WALL_MASK) continue;

                            for(int d = 0; d < 7; ++d) {
                                if(c & MASK[d]) {
                                    block_rho += 1.0;
                                    block_ux += CX[d];
                                    block_uy += CY[d];
                                }
                            }
                        }
                    }
                    int m_idx = macro_y * macro_width + macro_x;
                    macro_ux[m_idx] += block_ux;
                    macro_uy[m_idx] += block_uy;
                    macro_rho[m_idx] += block_rho;

                    // Накопление снимка в коротком окне последних SNAPSHOT_AVG_WINDOW шагов
                    if (STEPS - 1 - step < SNAPSHOT_AVG_WINDOW) {
                        snap_ux[m_idx] += block_ux;
                        snap_uy[m_idx] += block_uy;
                        snap_rho[m_idx] += block_rho;
                    }
                }
            }
        }
    }

#if MASS_MOMENTUM_TEST == 1
    cons.close();
    std::cout << "\nMASS_MOMENTUM_TEST: данные в conservation.csv. Симуляция без стен/forcing.\n";
    return 0;
#endif

    // Замер кинематической вязкости из профиля
    if (sample_count > 0 && body_force_steps > 0 && !ENABLE_OBSTACLE) {
        const double H = (double)(HEIGHT - 2);  // расстояние между внутренними рядами жидкости

        double u_max = 0.0;
        int y_at_max = 0;
        for (int y = 1; y < HEIGHT - 1; ++y) {
            double u = velocity_profile[y] / sample_count;
            if (u > u_max) { u_max = u; y_at_max = y; }
        }

        double rho_mean = 0.0;
        int rho_count = 0;
        for (int y = 1; y < HEIGHT - 1; ++y) {
            rho_mean += density_profile[y] / sample_count;
            rho_count++;
        }
        if (rho_count > 0) rho_mean /= rho_count;
        const double d_mean = rho_mean / 7.0;

        // Число жидких ячеек
        long long n_fluid = 0;
        for (int idx = 0; idx < WIDTH * HEIGHT; ++idx) {
            if (!(grid[idx] & WALL_MASK)) n_fluid++;
        }

        // Среднее число flip-ов за шаг после релаксации
        double n_flips_avg = (double)n_flips_total / (double)body_force_steps;

        double F = (n_fluid > 0 && rho_mean > 0.0)
            ? (2.0 * n_flips_avg / ((double)n_fluid * rho_mean))
            : 0.0;

        // Галилеев фактор g(d)
        double g_d = (d_mean < 1.0)
            ? 7.0 * (1.0 - 2.0 * d_mean) / (12.0 * (1.0 - d_mean))
            : 0.0;

        double nu_meas = (u_max > 0.0)
            ? (g_d * F * H * H) / (8.0 * u_max)
            : 0.0;

        double nu_theor = 0.0;
        if (d_mean > 0.0 && d_mean < 1.0) {
            double term = 28.0 * d_mean * (1.0 - d_mean)
                          * (1.0 - 8.0 * d_mean * (1.0 - d_mean) / 7.0);
            if (term > 0.0) nu_theor = 1.0 / term - 1.0 / 8.0;
        }

        const double c_s = std::sqrt(3.0 / 7.0);
        const double Ma = u_max / c_s;

        std::ofstream visc("viscosity.txt");
        visc << std::fixed << std::setprecision(6);
#if COLLISION_MODE == 0
        visc << "collision_mode    = 0 (equivalence classes — авторский режим)\n";
#else
        visc << "collision_mode    = 1 (canonical Wolf-Gladrow XOR)\n";
#endif
        visc << "WIDTH             = " << WIDTH << "\n";
        visc << "HEIGHT            = " << HEIGHT << "\n";
        visc << "STEPS             = " << STEPS << "\n";
        visc << "RELAX_TIME        = " << RELAX_TIME << "\n";
        visc << "sample_count      = " << sample_count << "\n";
        visc << "n_fluid_cells     = " << n_fluid << "\n";
        visc << "n_flips_avg       = " << n_flips_avg << "\n";
        visc << "rho_mean          = " << rho_mean << "\n";
        visc << "d_mean            = " << d_mean << "\n";
        visc << "u_max             = " << u_max << " (на y = " << y_at_max << ")\n";
        visc << "c_s (FHP-III)     = " << c_s << "\n";
        visc << "Mach = u/c_s      = " << Ma << "\n";
        visc << "H                 = " << H << "\n";
        visc << "F (per unit mass) = " << F << "\n";
        visc << "g(d)              = " << g_d << "\n";
        visc << "nu_measured       = " << nu_meas << "\n";
        visc << "nu_theoretical    = " << nu_theor << "\n";
        if (nu_theor > 0.0) {
            visc << "relative_error_%  = "
                 << ((nu_meas - nu_theor) / nu_theor * 100.0) << "\n";
        }
        visc << "\n";
        visc << "Примечание: nu_theoretical - формула Wolf-Gladrow для канонического FHP\n";
        visc << "  ν(d) = 1/[28·d·(1-d)·(1-8d(1-d)/7)] - 1/8\n";
        visc << "  Используется формула Пуазейля u_max = g·F·H²/(8ν), где g — фактор\n";
        visc << "  Галилеева нарушения. Линейная NSE справедлива при Ma << 1; при Ma > 0.2\n";
        visc << "  ожидается systematic offset ~Ma² от нелинейных O(u²) поправок в NSE.\n";
        visc << "  При уменьшении BODY_FORCE_PROB_VAL до 0.0001-0.0005 ошибка падает к ~0.\n";
        visc.close();
    }

    // Метаданные симуляции для визуализатора
    {
        std::ofstream meta("simulation_meta.txt");
        meta << "WIDTH           = " << WIDTH << "\n";
        meta << "HEIGHT          = " << HEIGHT << "\n";
        meta << "STEPS           = " << STEPS << "\n";
        meta << "RELAX_TIME      = " << RELAX_TIME << "\n";
        meta << "BODY_FORCE_PROB = " << BODY_FORCE_PROB << "\n";
        meta << "INITIAL_DENSITY = " << INITIAL_DENSITY << "\n";
        meta << "ENABLE_OBSTACLE = " << (ENABLE_OBSTACLE ? 1 : 0) << "\n";
        meta << "OBSTACLE_RADIUS = " << (ENABLE_OBSTACLE ? OBSTACLE_RADIUS_VAL : 0) << "\n";
        meta << "OBSTACLE_CX     = " << OBSTACLE_CX_VAL << "\n";
        meta << "OBSTACLE_CY     = " << OBSTACLE_CY_VAL << "\n";
        meta << "COLLISION_MODE  = " << COLLISION_MODE << "\n";
        meta.close();
    }

    // Сохранение 2D векторного поля
    std::ofstream vtk("vector_field.csv");
    vtk << "X,Y,U_x,U_y,Magnitude\n";
    for (int macro_y = 0; macro_y < macro_height; ++macro_y) {
        for (int macro_x = 0; macro_x < macro_width; ++macro_x) {
            int m_idx = macro_y * macro_width + macro_x;
            double total_rho = macro_rho[m_idx];

            if (total_rho > 0) {
                // Итоговая скорость - это суммарный импульс деленный на суммарную массу за все время
                double u_x = macro_ux[m_idx] / total_rho;
                double u_y = macro_uy[m_idx] / total_rho;
                double mag = std::sqrt(u_x*u_x + u_y*u_y);

                double real_x = macro_x * W + (macro_y * W % 2 == 0? 0.0 : 0.5);
                double real_y = macro_y * W * 0.866025;

                vtk << real_x << "," << real_y << "," << u_x << "," << u_y << "," << mag << "\n";
            }
        }
    }
    vtk.close();

    // Снимок поля скоростей в коротком временном окне
    {
        std::ofstream snap("vector_field_snapshot.csv");
        snap << "X,Y,U_x,U_y,Magnitude\n";
        for (int macro_y = 0; macro_y < macro_height; ++macro_y) {
            for (int macro_x = 0; macro_x < macro_width; ++macro_x) {
                int m_idx = macro_y * macro_width + macro_x;
                double total_rho = snap_rho[m_idx];
                if (total_rho > 0.0) {
                    double u_x = snap_ux[m_idx] / total_rho;
                    double u_y = snap_uy[m_idx] / total_rho;
                    double mag = std::sqrt(u_x*u_x + u_y*u_y);
                    double real_x = macro_x * W;
                    double real_y = macro_y * W * 0.866025;
                    snap << real_x << "," << real_y << "," << u_x << "," << u_y << "," << mag << "\n";
                }
            }
        }
        snap.close();
    }

    // Сохранение 1D профиля
    std::ofstream prof("liquid_poiseuille_profile.csv");
    prof << "Y,MacroVelocity_X,Density\n";
    for (int y = 1; y < HEIGHT - 1; ++y) {
        prof << y << "," << std::fixed << std::setprecision(6) 
             << (velocity_profile[y] / sample_count) << "," 
             << (density_profile[y] / sample_count) << "\n";
    }
    prof.close();
    
    std::cout << "\nМоделирование завершено. Сохранены файлы.\n";
    return 0;
}