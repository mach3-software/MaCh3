import re
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from sphinx.errors import ExtensionError

from api_navigation import ENTITY_TITLES, generate_navigation


class NavigationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.api = Path(self.temporary.name)
        (self.api / "xml").mkdir()
        self.nodes = []
        self.listing = self.api / "unabridged_api.rst.include"
        self.orphan = self.api / "unabridged_orphan.rst"
        self.root_page = self.api / "library_root.rst"
        self.app = SimpleNamespace(exhale_root=SimpleNamespace(
            root_directory=str(self.api),
            full_root_file_path=str(self.root_page),
            unabridged_api_file=str(self.listing),
            unabridged_orphan_file=str(self.orphan),
            all_nodes=self.nodes,
            groups=[],
        ), confdir=str(self.api), srcdir=str(self.api), config=SimpleNamespace(
            breathe_projects={"MaCh3": "xml"}, breathe_default_project="MaCh3",
        ))

    def node(self, name, kind="class", location=None):
        filename = f"{kind}_{len(self.nodes)}.rst"
        node = SimpleNamespace(
            name=name, kind=kind, file_name=filename, refid=f"{kind}_{len(self.nodes)}",
            def_in_file=SimpleNamespace(location=location) if location else None,
        )
        if kind == "file":
            node.location = location
        self.nodes.append(node)
        (self.api / filename).write_text(f"{name}\n{'=' * len(name)}\n")
        if kind in ("class", "struct"):
            (self.api / "xml" / f"{node.refid}.xml").write_text(
                f'<doxygen><compounddef id="{node.refid}" kind="{kind}"/></doxygen>'
            )
        return node

    def generate(self):
        self.root_page.write_text(
            "C++ API\n=======\n\n"
            ".. include:: page_view_hierarchy.rst.include\n\n"
            ".. include:: class_view_hierarchy.rst.include\n\n"
            ".. include:: file_view_hierarchy.rst.include\n\n"
            ".. include:: unabridged_api.rst.include\n"
        )
        self.listing.write_text(".. toctree::\n\n" + "".join(
            f"   {node.file_name}\n" for node in self.nodes if node.kind not in ("file", "dir")
        ))
        self.orphan.write_text(":orphan:\n\n.. toctree::\n\n" + "".join(
            f"   {node.file_name}\n" for node in self.nodes if node.kind in ("file", "dir")
        ))
        generate_navigation(self.app)

    def group(self, content):
        xml = self.api / "xml"
        xml.mkdir(exist_ok=True)
        (xml / "group_test.xml").write_text(
            '<doxygen><compounddef id="group_test" kind="group">'
            + content + "</compounddef></doxygen>"
        )
        self.app.exhale_root.groups = [SimpleNamespace(name="TestGroup", refid="group_test")]

    def test_group_links_use_existing_pages_for_classes_files_and_functions(self):
        zeta = self.node("Zeta", location="Fitters/Zeta.h")
        alpha = self.node("Alpha", location="Fitters/Alpha.h")
        header = self.node("Factory.h", kind="file", location="Fitters/Factory.h")
        function = self.node("Factory", kind="function", location="Fitters/Factory.h")
        self.group(
            f'<innerclass refid="{zeta.refid}">Zeta</innerclass>'
            f'<innerclass refid="{alpha.refid}">Alpha</innerclass>'
            f'<innerclass refid="{alpha.refid}">Alpha</innerclass>'
            f'<innerfile refid="{header.refid}">Factory.h</innerfile>'
            f'<sectiondef><memberdef id="{function.refid}"/></sectiondef>'
        )
        self.generate()
        content = (self.api / "_navigation/groups/TestGroup.rst.include").read_text()
        self.assertIn(f":doc:`Alpha </{alpha.file_name.removesuffix('.rst')}>`", content)
        self.assertLess(content.index("Alpha"), content.index("Zeta"))
        self.assertEqual(content.count(":doc:`Alpha"), 1)
        self.assertIn("Functions\n---------", content)
        self.assertIn(f":doc:`Factory </{function.file_name.removesuffix('.rst')}>`", content)
        self.assertIn("Files\n-----", content)
        self.assertIn(f":doc:`Factory.h </{header.file_name.removesuffix('.rst')}>`", content)

    def test_group_unknown_member_fails_explicitly(self):
        self.group('<innerclass refid="missing">Missing</innerclass>')
        with self.assertRaisesRegex(ExtensionError, "TestGroup has an unknown member: missing"):
            self.generate()

    def test_group_member_without_page_fails_explicitly(self):
        node = self.node("Missing", location="Missing.h")
        (self.api / node.file_name).unlink()
        self.group(f'<innerclass refid="{node.refid}">Missing</innerclass>')
        with self.assertRaisesRegex(ExtensionError, "member page does not exist"):
            self.generate()

    def test_source_directory_section_precedes_preserved_hierarchies(self):
        self.node("Handler", location="Samples/Handler.h")
        self.generate()
        content = self.root_page.read_text()
        includes = re.findall(r"^\.\. include:: (.+)$", content, re.MULTILINE)
        self.assertEqual(includes, [
            self.listing.name,
            "page_view_hierarchy.rst.include",
            "class_view_hierarchy.rst.include",
            "file_view_hierarchy.rst.include",
        ])
        self.assertTrue(content.startswith("C++ API\n=======\n\n"))

    def test_nested_directories_and_alphabetical_entities(self):
        zeta = self.node("Zeta", location="Fitters/Algorithms/Zeta.h")
        alpha = self.node("Alpha", location="Fitters/Algorithms/Alpha.h")
        self.node("Handler", location="Parameters/Handler.h")
        self.generate()
        self.assertIn("_navigation/symbols/Fitters/index.rst", self.listing.read_text())
        fitters = self.api / "_navigation/symbols/Fitters/index.rst"
        self.assertIn("Algorithms/index.rst", fitters.read_text())
        algorithms = fitters.parent / "Algorithms/index.rst"
        self.assertIn("Classes\n-------", algorithms.read_text())
        self.assertLess(algorithms.read_text().index(alpha.file_name), algorithms.read_text().index(zeta.file_name))
        self.assertNotIn("class_", self.listing.read_text())

    def test_entity_types_are_separate_and_empty_categories_are_omitted(self):
        examples = [
            self.node("AClass", kind="class", location="Samples/A.h"),
            self.node("AStruct", kind="struct", location="Samples/A.h"),
            self.node("AFunction", kind="function", location="Samples/A.h"),
            self.node("AVariable", kind="variable", location="Samples/A.h"),
            self.node("AnEnum", kind="enum", location="Samples/A.h"),
            self.node("AnAlias", kind="typedef", location="Samples/A.h"),
            self.node("AMacro", kind="define", location="Samples/A.h"),
            self.node("AUnion", kind="union", location="Samples/A.h"),
        ]
        self.generate()
        folder = self.api / "_navigation/symbols/Samples"
        content = (folder / "index.rst").read_text()
        for node in examples:
            title = ENTITY_TITLES[node.kind]
            self.assertIn(f"{title}\n{'-' * len(title)}", content)
            self.assertIn(node.file_name, content)
        self.assertEqual(list(folder.glob("*.rst")), [folder / "index.rst"])
        self.nodes.clear()
        self.node("OnlyClass", location="Samples/A.h")
        self.generate()
        content = (folder / "index.rst").read_text()
        self.assertIn("Classes\n-------", content)
        self.assertNotIn("Functions\n---------", content)

    def test_all_pages_have_exactly_one_navigation_parent(self):
        self.node("Handler", location="Samples/Handler.h")
        self.node("Sample", kind="file", location="Samples/Handler.h")
        self.node("Samples", kind="dir")
        self.node("M3", kind="namespace")
        self.node("Definitions", kind="page")
        self.generate()
        links = []
        for path in [self.listing, *self.api.glob("_navigation/**/*.rst")]:
            links.extend((path.parent / entry).resolve() for entry in re.findall(
                r"^   (\S+\.rst)$", path.read_text(), re.MULTILINE,
            ))
        for node in self.nodes:
            self.assertEqual(links.count((self.api / node.file_name).resolve()), 1, node.name)
        self.assertNotIn("toctree", self.orphan.read_text())

    def test_root_level_header_and_unlocated_entity_are_reachable(self):
        top = self.node("Top", location="Top.h")
        unknown = self.node("Unknown")
        self.generate()
        self.assertIn(top.file_name, self.listing.read_text())
        fallback = self.api / "_navigation/symbols/Other API entities/index.rst"
        self.assertIn(unknown.file_name, fallback.read_text())

    def test_old_generated_indexes_are_removed(self):
        self.node("Old", location="Old/Old.h")
        self.generate()
        self.nodes.clear()
        self.node("New", location="New/New.h")
        self.generate()
        self.assertFalse((self.api / "_navigation/symbols/Old/index.rst").exists())
        self.assertTrue((self.api / "_navigation/symbols/New/index.rst").exists())

    def test_missing_exhale_mapping_fails_explicitly(self):
        self.listing.write_text(".. toctree::\n\n   unknown.rst\n")
        self.orphan.write_text(":orphan:\n")
        with self.assertRaisesRegex(ExtensionError, "cannot identify"):
            generate_navigation(self.app)

    def test_missing_page_fails_explicitly(self):
        node = self.node("Missing", location="Samples/Missing.h")
        (self.api / node.file_name).unlink()
        with self.assertRaisesRegex(ExtensionError, "does not exist"):
            self.generate()

    def test_class_without_nested_types_is_not_modified(self):
        outer = self.node("Outer", location="Outer.h")
        page = self.api / outer.file_name
        original = "   :members:\n   :protected-members:\n   :private-members:\n"
        page.write_text(original)
        self.generate()
        self.assertEqual(page.read_text(), original)

    def test_nested_types_use_separate_pages_and_keep_all_member_visibilities(self):
        outer = self.node("Outer", location="Samples/Outer.h")
        public = self.node("Outer::Public", kind="struct", location="Samples/Outer.h")
        private = self.node("Outer::Private", location="Samples/Outer.h")
        page = self.api / outer.file_name
        page.write_text(
            ".. doxygenclass:: Outer\n"
            "   :members:\n   :protected-members:\n   :private-members:\n"
            "   :undoc-members:\n   :allow-dot-graphs:\n"
        )
        (self.api / "xml" / f"{outer.refid}.xml").write_text(
            f'<doxygen><compounddef id="{outer.refid}" kind="class">'
            f'<innerclass refid="{public.refid}" prot="public">Outer::Public</innerclass>'
            f'<innerclass refid="{private.refid}" prot="private">Outer::Private</innerclass>'
            '<sectiondef><memberdef prot="public"><name>method</name></memberdef>'
            '<memberdef prot="protected"><name>helper</name></memberdef>'
            '<memberdef prot="private"><name>state</name></memberdef>'
            '<memberdef prot="public"><name>method</name></memberdef>'
            '</sectiondef></compounddef></doxygen>'
        )
        self.generate()
        content = page.read_text()
        self.assertIn("   :members: helper, method, state\n", content)
        self.assertNotIn(":protected-members:", content)
        self.assertNotIn(":private-members:", content)
        self.assertIn(":undoc-members:", content)
        self.assertIn(":allow-dot-graphs:", content)
        self.assertIn(public.file_name, (self.api / "_navigation/symbols/Samples/index.rst").read_text())
        self.assertIn(private.file_name, (self.api / "_navigation/symbols/Samples/index.rst").read_text())

    def test_nested_type_without_other_members_does_not_render_everything(self):
        outer = self.node("Empty", location="Empty.h")
        child = self.node("Empty::Nested", kind="struct", location="Empty.h")
        page = self.api / outer.file_name
        page.write_text("   :members:\n   :protected-members:\n   :private-members:\n")
        (self.api / "xml" / f"{outer.refid}.xml").write_text(
            f'<doxygen><compounddef id="{outer.refid}">'
            f'<innerclass refid="{child.refid}">Empty::Nested</innerclass>'
            '</compounddef></doxygen>'
        )
        self.generate()
        self.assertNotIn(":members:", page.read_text())
        self.assertNotIn(":private-members:", page.read_text())
        self.assertNotIn(":protected-members:", page.read_text())

    def test_nested_type_without_page_fails_explicitly(self):
        outer = self.node("Outer", location="Outer.h")
        (self.api / "xml" / f"{outer.refid}.xml").write_text(
            f'<doxygen><compounddef id="{outer.refid}">'
            '<innerclass refid="missing">Outer::Nested</innerclass>'
            '</compounddef></doxygen>'
        )
        with self.assertRaisesRegex(ExtensionError, "has no Exhale page"):
            self.generate()

    def test_unrepresentable_member_names_fail_explicitly(self):
        outer = self.node("Outer", location="Outer.h")
        child = self.node("Outer::Nested", kind="struct", location="Outer.h")
        for name in ("operator,", "Nested"):
            with self.subTest(name=name):
                (self.api / "xml" / f"{outer.refid}.xml").write_text(
                    f'<doxygen><compounddef id="{outer.refid}">'
                    f'<innerclass refid="{child.refid}">Outer::Nested</innerclass>'
                    f'<sectiondef><memberdef prot="public"><name>{name}</name></memberdef></sectiondef>'
                    '</compounddef></doxygen>'
                )
                with self.assertRaises(ExtensionError):
                    self.generate()

    def test_absolute_or_parent_source_paths_fail_explicitly(self):
        for location in ("/outside/Header.h", "../outside/Header.h"):
            with self.subTest(location=location):
                self.nodes.clear()
                self.node("Outside", location=location)
                with self.assertRaisesRegex(ExtensionError, "repository-relative"):
                    self.generate()


if __name__ == "__main__":
    unittest.main()
