import json, pathlib, runpy, sys
config, output = sys.argv[1:]
sys.argv = [config]
namespace = runpy.run_path(config)
parent = namespace['process']
forest = namespace.get('forestProcess', parent)
def modules(process):
    return {name: obj.dumpPython() for group in (process.producers_(), process.filters_(), process.analyzers_()) for name, obj in group.items()}
result = {'parent_name': parent.name_(), 'forest_name': forest.name_(),
          'parent_modules': modules(parent), 'forest_modules': modules(forest),
          'output': parent.TFileService.fileName.value(),
          'source': list(parent.source.fileNames),
          'max_events': parent.maxEvents.input.value()}
pathlib.Path(output).write_text(json.dumps(result, indent=2) + '\n')
