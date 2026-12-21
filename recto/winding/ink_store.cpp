// Create a new VC3D surface store or read one current surface in read-only mode.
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

// Read a single saved snapshot without opening the user's store for writing.
// Only the coordinate binding, identifiers and grid are needed for the return trip.
int inspect(const char* path, std::string object) {
    using namespace vc::objects;
    OpenOptions options;
    options.readOnly = true;
    auto store = ObjectStore::open(path, options);
    auto txn = store.read();
    Json rows = Json::array();
    if (object.empty()) {
        for (const auto& rec : store.objectsByKind(txn, "surface")) {
            rows.push_back({{"name", rec.name}, {"uuid", rec.uuid}});
        }
        std::cout << rows.dump() << '\n';
        return 0;
    }
    const auto rev = store.currentObjectRevision(txn, object);
    if (!rev || rev->deleted || rev->record.retired || !rev->geometryRevision ||
        rev->record.kind != "surface" || !rev->record.surface)
        throw std::runtime_error("Select a live surface with stored points");
    const auto& record = rev->record;
    const auto& surface = *record.surface;
    const Json meta = Json::parse(record.meta);
    const auto geo = store.readGeometryData(txn, *rev->geometryRevision, 64*1024*1024);
    if (geo.kind != "surface" || geo.coordinateSystem != "source_xyz")
        throw std::runtime_error("Expected source XYZ for one surface");
    const GeometryArray *xyz=nullptr, *mask=nullptr, *excluded=nullptr;
    Json ignored = Json::array();
    const auto h = surface.gridHeight, w = surface.gridWidth;
    for (const auto& item : geo.arrays) {
        if (item.name == "points") {
            if (item.dtype != "<f4" || item.shape != std::vector<int64_t>{h,w,3})
                throw std::runtime_error("Expected H x W x 3 float points");
            xyz=&item;
        } else if (item.name == "valid" || item.name == "mask" || item.name == "growth_exclusions") {
            if (item.dtype != "|u1" || (item.shape != std::vector<int64_t>{h,w}
                && item.shape != std::vector<int64_t>{h,w,1}))
                throw std::runtime_error("Check the surface mask format");
            auto& channel = item.name == "growth_exclusions" ? excluded : mask;
            if (channel) throw std::runtime_error("Ambiguous surface mask");
            channel=&item;
        } else {
            ignored.push_back(item.name);
        }
    }
    if (!xyz) throw std::runtime_error("No XYZ array");
    const Json header = {{"name",record.name},{"uuid",object},{"revision",rev->uuid},
                         {"geometry",*rev->geometryRevision},{"scale",Json::parse(geo.attributes).at("scale")},
                         {"rows",h},{"cols",w},{"has_mask",mask!=nullptr},
                         {"has_exclusions",excluded!=nullptr},{"protocol",2},
                         {"coordinates",meta.at("coordinates")},{"ignored",ignored}};
    std::cout << header.dump() << '\n';
    for (const auto* a : {xyz,mask,excluded}) {
        if (a) std::cout.write(reinterpret_cast<const char*>(a->bytes.data()),a->bytes.size());
    }
    return 0;
}

int main(int argc, char **argv) try {
    using namespace vc::objects;
    static_assert(std::endian::native == std::endian::little && sizeof(float) == 4);
    if (argc == 3 && std::string(argv[1]) == "--list") return inspect(argv[2], "");
    if (argc == 4 && std::string(argv[1]) == "--read") return inspect(argv[2], argv[3]);
    const bool native = argc == 3 && std::string(argv[1]) == "--native";
    if (native) { --argc; ++argv; }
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
            if (rows < 2 || rows > 2048 || cols < 2 || cols > 2048)
                throw std::runtime_error("Check grid size");
            const auto upper = native ? entry.at("shape_xyz").get<std::array<int,3>>()
                                      : std::array<int,3>{256,256,256};
            const Json scale = native ? entry.at("scale") : Json::array({0.5, 0.5});
            GeometryData geo;
            geo.kind = "surface";
            geo.attributes = Json{{"scale",scale}}.dump();
            GeometryArray points{"points", "<f4", {rows,cols,3}, {}};
            points.bytes.resize(rows * cols * 3 * sizeof(float));
            std::cin.read(reinterpret_cast<char*>(points.bytes.data()), points.bytes.size());
            if (!std::cin) throw std::runtime_error("Incomplete grid");
            for (size_t i = 0; i < points.bytes.size(); i += 3 * sizeof(float)) {
                float xyz[3];
                std::memcpy(xyz, points.bytes.data()+i, sizeof(xyz));
                if (xyz[0] == -1 && xyz[1] == -1 && xyz[2] == -1) continue;
                for (int k = 0; k < 3; ++k)
                    if (!(xyz[k] >= 0 && xyz[k] <= upper[k] - 1))
                        throw std::runtime_error("Expected XYZ inside the selected scan");
            }
            geo.arrays.push_back(std::move(points));
            // Store validity is a grid named valid. Growth exclusions are
            // separate, even where an edit left no XYZ samples to translate.
            for (const auto* channel : {"valid", "growth_exclusions"}) {
                if (!entry.value(std::string("with_")+channel, false)) continue;
                GeometryArray plane{channel, "|u1", {rows,cols}, {}};
                plane.bytes.resize(rows * cols);
                std::cin.read(reinterpret_cast<char*>(plane.bytes.data()), plane.bytes.size());
                if (!std::cin) throw std::runtime_error("Incomplete surface channel");
                geo.arrays.push_back(std::move(plane));
            }
            SurfaceProvenance source{"scroll-layers",
                                     native ? entry.at("return_record") : Json::object(), {}};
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
    std::cerr << "Surface store error " << e.what() << "\n";
    return 1;
}
