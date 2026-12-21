// Build a brand-new local VC3D surface store from XYZ grids on standard input.
// Requires the public Villa object-store headers and a matching vc_core.
#include "vc_object_store/objects/SurfaceCreate.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Json = nlohmann::json;

int main(int argc, char **argv) try {
    using namespace vc::objects;
    static_assert(std::endian::native == std::endian::little && sizeof(float) == 4);
    if (argc != 2 || std::filesystem::exists(argv[1]))
        throw std::invalid_argument("Provide a new .vcobj file");
    std::string line;
    if (!std::getline(std::cin, line)) throw std::runtime_error("Missing surface list");
    auto info = Json::parse(line);
    if (!info.is_array() || info.empty() || info.size() > 20)
        throw std::runtime_error("Expected 1 to 20 local grids");
    OpenOptions opts;
    opts.author = "ink-review";
    auto store = ObjectStore::create(argv[1], opts);
    {
        auto txn = store.write();
        for (const auto& entry : info) {
            const int rows = entry.at("rows"), cols = entry.at("cols");
            if (rows < 2 || rows > 512 || cols < 2 || cols > 512)
                throw std::runtime_error("Check grid size");
            GeometryData geo;
            geo.kind = "surface";
            geo.attributes = Json{{"scale", {0.5, 0.5}}}.dump();
            GeometryArray points{"points", "<f4", {rows,cols,3}, {}};
            points.bytes.resize(rows * cols * 3 * sizeof(float));
            std::cin.read(reinterpret_cast<char*>(points.bytes.data()), points.bytes.size());
            if (!std::cin) throw std::runtime_error("Incomplete grid");
            for (size_t i = 0; i < points.bytes.size(); i += 3 * sizeof(float)) {
                float xyz[3];
                std::memcpy(xyz, points.bytes.data()+i, sizeof(xyz));
                if (xyz[0] == -1 && xyz[1] == -1 && xyz[2] == -1) continue;
                for (auto v : xyz)
                    if (!(v >= 0 && v <= 255))
                        throw std::runtime_error("Expected crop-local XYZ");
            }
            geo.arrays.push_back(std::move(points));
            SurfaceProvenance source{"scroll-layers", Json::object(), {}};
            createSurface(store, txn, entry.at("uuid").get<std::string>(),
                          entry.at("name").get<std::string>(), {"ink-review"},
                          Json{{"volume_uuid", entry.at("volume").get<std::string>()}, {"scale_factor", 1.0}},
                          source, Json::object(), geo);
        }
        txn.commit();
    }
    store.checkpoint();
    std::cout << info.size() << " surfaces created\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr << "Surface import failed " << e.what() << "\n";
    return 1;
}
