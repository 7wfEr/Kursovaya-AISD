#include <iostream>
#include <vector>
#include <random>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <queue>
#include <map>
#include <cmath>
#include <limits>
#include <functional>
#include <chrono>
using namespace std;
using namespace std::chrono;
struct Edge {
    int target;
    int weight;
};
class GraphGenerator {
private:
    mt19937 rng;
public:
    GraphGenerator() : rng(random_device{}()) {}
    vector<vector<int>> generateCompleteGraph(const int vertices) {
        vector<vector<int>> adj(vertices);
        for (int i = 0; i < vertices; i++) {
            for (int j = 0; j < vertices; j++) { if (i != j) adj[i].push_back(j); }
        }
        return adj;
    }
    vector<vector<int>> generateConstantDegreeGraph(const int vertices, const int degree) {
        if (vertices <= 0) {
            cout << "Ошибка: количество вершин должно быть положительным!\n";
            return vector<vector<int>>();
        }
        if (vertices * degree % 2 != 0) {
            cout << "Ошибка: vertices * degree должно быть четным числом!\n";
            cout << "Попробуйте изменить количество вершин или степень.\n";
            return vector<vector<int>>();
        }
        if (degree >= vertices) {
            cout << "Ошибка: степень должна быть меньше количества вершин!\n";
            return vector<vector<int>>();
        }
        vector<vector<int>> adj(vertices);
        vector<int> stubs;
        for (int i = 0; i < vertices; i++) {
            for (int j = 0; j < degree; j++) stubs.push_back(i);
        }
        shuffle(stubs.begin(), stubs.end(), rng);
        for (size_t i = 0; i < stubs.size(); i += 2) {
            int u = stubs[i];
            int v = stubs[i + 1];
            if (u != v && find(adj[u].begin(), adj[u].end(), v) == adj[u].end()) {
                adj[u].push_back(v);
                adj[v].push_back(u);
            }
            else {
                for (size_t j = i + 2; j < stubs.size(); j++) {
                    int w = stubs[j];
                    if (u != w && find(adj[u].begin(), adj[u].end(), w) == adj[u].end()) {
                        adj[u].push_back(w);
                        adj[w].push_back(u);
                        swap(stubs[i + 1], stubs[j]);
                        break;
                    }
                }
            }
        }

        return adj;
    }
};
class AStar {
private:
    struct Node {
        int vertex;
        double f_score;
        Node(int v, double f) : vertex(v), f_score(f) {}
        bool operator>(const Node& other) const {
            return f_score > other.f_score;
        }
    };
    double heuristic(int from, int to, const vector<pair<double, double>>& positions) {
        if (positions.empty()) { return 0; }
        double dx = positions[from].first - positions[to].first;
        double dy = positions[from].second - positions[to].second;
        return sqrt(dx * dx + dy * dy);
    }
    vector<int> reconstructPath(const map<int, int>& cameFrom, int current) {
        vector<int> path;
        path.push_back(current);
        while (cameFrom.find(current) != cameFrom.end()) {
            current = cameFrom.at(current);
            path.push_back(current);
        }
        reverse(path.begin(), path.end());
        return path;
    }

public:
    vector<int> findPath(const vector<vector<Edge>>& graph, int start, int goal,
        const vector<pair<double, double>>& positions,
        double& executionTime) {
        if (graph.empty()) {
            cout << "Граф пуст!\n";
            return {};
        }
        if (start < 0 || start >= graph.size() || goal < 0 || goal >= graph.size()) {
            cout << "Неверные начальная или конечная вершина!\n";
            return {};
        }
        if (start == goal) {
            cout << "Начальная и конечная вершины совпадают!\n";
            return { start };
        }
        auto startTime = high_resolution_clock::now();
        priority_queue<Node, vector<Node>, greater<Node>> openSet;
        map<int, bool> closedSet;
        map<int, double> gScore;
        for (size_t i = 0; i < graph.size(); i++) gScore[i] = numeric_limits<double>::infinity();
        gScore[start] = 0;
        map<int, double> fScore;
        for (size_t i = 0; i < graph.size(); i++) fScore[i] = numeric_limits<double>::infinity();
        fScore[start] = heuristic(start, goal, positions);
        map<int, int> cameFrom;
        openSet.push(Node(start, fScore[start]));
        while (!openSet.empty()) {
            Node current = openSet.top();
            openSet.pop();
            if (current.vertex == goal) {
                auto endTime = high_resolution_clock::now();
                executionTime = duration<double, milli>(endTime - startTime).count();
                return reconstructPath(cameFrom, current.vertex);
            }
            if (closedSet[current.vertex]) continue;
            closedSet[current.vertex] = true;
            for (const Edge& edge : graph[current.vertex]) {
                int neighbor = edge.target;
                if (closedSet[neighbor]) {
                    continue;
                }
                double tentativeGScore = gScore[current.vertex] + edge.weight;
                if (tentativeGScore < gScore[neighbor]) {
                    cameFrom[neighbor] = current.vertex;
                    gScore[neighbor] = tentativeGScore;
                    fScore[neighbor] = gScore[neighbor] + heuristic(neighbor, goal, positions);
                    openSet.push(Node(neighbor, fScore[neighbor]));
                }
            }
        }
        auto endTime = high_resolution_clock::now();
        executionTime = duration<double, milli>(endTime - startTime).count();
        return {};
    }
    vector<vector<Edge>> convertGraphForAStar(const vector<vector<int>>& adj,
        const vector<vector<int>>& weights) {
        vector<vector<Edge>> graph(adj.size());
        for (size_t i = 0; i < adj.size(); i++) {
            for (size_t j = 0; j < adj[i].size(); j++) {
                Edge edge;
                edge.target = adj[i][j];
                edge.weight = (i < weights.size() && j < weights[i].size()) ? weights[i][j] : 1;
                graph[i].push_back(edge);
            }
        }
        return graph;
    }
    vector<pair<double, double>> generateRandomPositions(int n) {
        vector<pair<double, double>> positions(n);
        random_device rd;
        mt19937 gen(rd());
        uniform_real_distribution<> dis(0.0, 100.0);
        for (int i = 0; i < n; i++) positions[i] = make_pair(dis(gen), dis(gen));
        return positions;
    }
};
class FloydWarshall {
public:
    struct Result {
        vector<vector<double>> distances;
        vector<vector<int>> next;
        double executionTime;
    };
    Result findShortestPaths(const vector<vector<Edge>>& graph, int start, int goal) {
        int n = graph.size();
        Result result;
        auto startTime = high_resolution_clock::now();
        vector<vector<double>> dist(n, vector<double>(n, numeric_limits<double>::infinity()));
        vector<vector<int>> next(n, vector<int>(n, -1));
        for (int i = 0; i < n; i++) {
            dist[i][i] = 0;
            for (const Edge& edge : graph[i]) {
                if (edge.weight < dist[i][edge.target]) {
                    dist[i][edge.target] = edge.weight;
                    next[i][edge.target] = edge.target;
                }
            }
        }
        for (int k = 0; k < n; k++) {
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    if (dist[i][k] < numeric_limits<double>::infinity() &&
                        dist[k][j] < numeric_limits<double>::infinity() &&
                        dist[i][k] + dist[k][j] < dist[i][j]) {
                        dist[i][j] = dist[i][k] + dist[k][j];
                        next[i][j] = next[i][k];
                    }
                }
            }
        }
        auto endTime = high_resolution_clock::now();
        result.executionTime = duration<double, milli>(endTime - startTime).count();
        result.distances = dist;
        result.next = next;
        return result;
    }
    vector<int> reconstructPath(const vector<vector<int>>& next, int start, int goal) {
        if (next[start][goal] == -1) return {};
        vector<int> path;
        path.push_back(start);
        int current = start;
        while (current != goal) {
            current = next[current][goal];
            path.push_back(current);
        }
        return path;
    }
    vector<vector<Edge>> convertGraphForFloydWarshall(const vector<vector<int>>& adj,
        const vector<vector<int>>& weights) {
        vector<vector<Edge>> graph(adj.size());
        for (size_t i = 0; i < adj.size(); i++) {
            for (size_t j = 0; j < adj[i].size(); j++) {
                Edge edge;
                edge.target = adj[i][j];
                edge.weight = (i < weights.size() && j < weights[i].size()) ? weights[i][j] : 1;
                graph[i].push_back(edge);
            }
        }
        return graph;
    }
};

int main() {
    setlocale(LC_ALL, "Russian");
    GraphGenerator generator;
    AStar astar;
    FloydWarshall floydWarshall;
    int choice;
    cout << " ГЕНЕРАТОР ГРАФОВ И АЛГОРИТМЫ ПОИСКА ПУТИ \n";
    do {
        cout << "Выберите тип графа для генерации:\n";
        cout << "1. Полный граф (все вершины соединены со всеми)\n";
        cout << "2. Граф с постоянной степенью вершин\n";
        cout << "0. Выход\n";
        cout << "\nВаш выбор: ";
        cin >> choice;
        if (choice == 0) break;
        vector<vector<int>> graph;
        int vertices;
        switch (choice) {
        case 1: {
            cout << "Количество вершин в полном графе: "; cin >> vertices;
            if (vertices < 1) {
                cout << "Ошибка: количество вершин должно быть положительным!\n";
                continue;
            }
            graph = generator.generateCompleteGraph(vertices);
            break;
        }
        case 2: {
            cout << "Количество вершин в графе: ";
            cin >> vertices;
            if (vertices < 1) {
                cout << "Ошибка: количество вершин должно быть положительным!\n";
                continue;
            }
            int degree;
            cout << "Степень каждой вершины (должна быть < " << vertices << "): ";
            cin >> degree;
            graph = generator.generateConstantDegreeGraph(vertices, degree);
            break;
        }
        default:
            cout << "Неверный выбор!\n";
            continue;
        }
        if (!graph.empty()) {
            cout << "\n✓ Граф успешно создан! Вершин: " << graph.size() << '\n';
            random_device rd;
            mt19937 gen(rd());
            uniform_int_distribution<> weight_dist(1, 10);
            vector<vector<int>> weights(graph.size());
            for (size_t i = 0; i < graph.size(); i++) {
                for (int neighbor : graph[i]) weights[i].push_back(weight_dist(gen));
            }
            int start = 0;
            int goal = graph.size() - 1;
            cout << "        АЛГОРИТМ A* - ПОИСК ПУТИ       \n";
            vector<vector<Edge>> astarGraph = astar.convertGraphForAStar(graph, weights);
            vector<pair<double, double>> positions = astar.generateRandomPositions(graph.size());
            cout << "Поиск пути от вершины " << start << " к вершине " << goal << '\n';
            double astarExecutionTime = 0.0;
            vector<int> astarPath = astar.findPath(astarGraph, start, goal, positions, astarExecutionTime);
            if (!astarPath.empty()) {
                cout << "✓ Путь найден!\n";
                cout << "Найденный путь от " << start << " к " << goal << ":\n";
                cout << "Путь: ";
                for (size_t i = 0; i < astarPath.size(); i++) {
                    cout << astarPath[i];
                    if (i < astarPath.size() - 1) cout << " -> ";
                }
                cout << '\n';
                cout << "Длина пути (количество вершин): " << astarPath.size() << '\n';
            }
            else cout << "✗ Путь от " << start << " к " << goal << " не найден!\n";
            cout << fixed << setprecision(6);
            cout << "\nВремя выполнения алгоритма A*: " << astarExecutionTime << " мс\n";
            if (astarExecutionTime < 1.0) cout << "В микросекундах: " << astarExecutionTime * 1000.0 << " мкс\n";
            if (astarExecutionTime > 1000.0) cout << "В секундах: " << astarExecutionTime / 1000.0 << " с\n";

            cout << "   АЛГОРИТМ ФЛОЙДА-УОРШЕЛЛА - ПОИСК ПУТИ\n";
            vector<vector<Edge>> floydGraph = floydWarshall.convertGraphForFloydWarshall(graph, weights);
            cout << "Поиск кратчайших путей между всеми вершинами...\n";
            FloydWarshall::Result floydResult = floydWarshall.findShortestPaths(floydGraph, start, goal);
            vector<int> floydPath = floydWarshall.reconstructPath(floydResult.next, start, goal);
            if (!floydPath.empty()) {
                cout << "✓ Путь найден!\n";
                cout << "Найденный путь от " << start << " к " << goal << ":\n";
                cout << "Путь: ";
                for (size_t i = 0; i < floydPath.size(); i++) {
                    cout << floydPath[i];
                    if (i < floydPath.size() - 1) cout << " -> ";
                }
                cout << '\n';
                cout << "Длина пути (количество вершин): " << floydPath.size() << '\n';
                cout << "Стоимость пути: " << floydResult.distances[start][goal] << '\n';
            }
            else  cout << "✗ Путь от " << start << " к " << goal << " не найден!\n";
            cout << "\nВремя выполнения алгоритма Флойда-Уоршелла: " << floydResult.executionTime << " мс\n";
            if (floydResult.executionTime < 1.0) cout << "В микросекундах: " << floydResult.executionTime * 1000.0 << " мкс\n";
            if (floydResult.executionTime > 1000.0) cout << "В секундах: " << floydResult.executionTime / 1000.0 << " с\n";
        }
        cout << "\n=========================================\n\n";
    } while (choice != 0);
    cout << "Программа завершена.\n";
}