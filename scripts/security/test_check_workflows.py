"""Offline regression tests for explicit public compatibility workflow controls."""
from pathlib import Path
import importlib.util,json,unittest

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
spec=importlib.util.spec_from_file_location('workflow_policy',HERE/'check_workflows.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
APPROVED=json.loads((ROOT/'scripts/security/action-pins.json').read_text())['actions']

class WorkflowPolicyTests(unittest.TestCase):
    def text(self,name='R-CMD-check.yaml'):
        return (ROOT/'.github/workflows'/name).read_text()
    def errors(self,text):return m.inspect(text,APPROVED)[0]
    def test_current_two_workflows_pass(self):
        for name in ('R-CMD-check.yaml','hf-ag-example.yaml'):
            self.assertEqual(self.errors(self.text(name)),[],name)
    def test_raw_result_uploads_require_never_including_failure(self):
        for value in ("'false'",'false',"'true'",'never'):
            self.assertTrue(any('raw check'in e for _,e in self.errors(self.text().replace("upload-results: 'never'",'upload-results: '+value))))
        self.assertTrue(self.errors(self.text().replace("          upload-results: 'never'\n",'')))
    def test_snapshots_require_quoted_false(self):
        for value in ('true',"'always'",'false'):
            self.assertTrue(any('snapshot'in e for _,e in self.errors(self.text().replace("upload-snapshots: 'false'",'upload-snapshots: '+value))))
    def test_installer_cannot_receive_job_token(self):
        for name in ('R-CMD-check.yaml','hf-ag-example.yaml'):
            text=self.text(name).replace("id: dependencies\n        env:\n          GITHUB_PAT: ''",'id: dependencies\n        env:\n          GITHUB_PAT: ${{ github.token }}')
            self.assertTrue(any('explicitly empty'in e for _,e in self.errors(text)))
    def test_each_installer_credential_variable_must_be_empty(self):
        for key in m.CREDENTIAL_KEYS:
            text=self.text().replace("          "+key+": ''",'          '+key+': SYNTHETIC_NONEMPTY')
            self.assertTrue(any('explicitly empty'in e for _,e in self.errors(text)))
    def test_missing_duplicate_and_null_installer_env_reject(self):
        for value in ('null',"''\n          GITHUB_PAT: ''"):
            text=self.text().replace("id: dependencies\n        env:\n          GITHUB_PAT: ''",'id: dependencies\n        env:\n          GITHUB_PAT: '+value)
            self.assertTrue(any('explicitly empty'in e for _,e in self.errors(text)))
    def test_value_printing_or_vanilla_guard_rejects(self):
        for text in (self.text().replace('shell: Rscript {0}','shell: Rscript --vanilla {0}',1),self.text().replace('cat("Installer credential environment empty:", all(empty), "\\n")','print(Sys.getenv(keys))')):
            self.assertTrue(any('R-startup credential guard'in e for _,e in self.errors(text)))
    def test_guard_must_be_immediately_before_installer(self):
        text=self.text().replace('      - uses: r-lib/actions/setup-r-dependencies@','      - name: Intervening script\n        run: echo synthetic\n      - uses: r-lib/actions/setup-r-dependencies@')
        self.assertTrue(any('immediately follow'in e for _,e in self.errors(text)))
    def test_environment_must_upload_before_package_check(self):
        text=self.text();start=text.index('      - uses: r-lib/actions/check-r-package@');check=text[start:];text=text[:start]
        stage=text.index('      - name: Stage scanned diagnostic metadata');text=text[:stage]+check+text[stage:]
        self.assertTrue(any('immediately after capture'in e or 'before package/HF'in e for _,e in self.errors(text)))
    def test_environment_must_upload_before_HF_package_install(self):
        text=self.text('hf-ag-example.yaml');start=text.index('      - name: Install geoCensor');tests=text[start:];text=text[:start]
        stage=text.index('      - name: Stage scanned diagnostic metadata');text=text[:stage]+tests+text[stage:]
        self.assertTrue(self.errors(text))
    def test_upload_cannot_point_at_raw_check_directory(self):
        text=self.text().replace('path: ${{ runner.temp }}/security-artifacts/${{ matrix.config.os }}-${{ matrix.config.r }}','path: check')
        self.assertTrue(any('only the staged'in e for _,e in self.errors(text)))
    def test_upload_condition_cannot_wait_for_test_failure(self):
        text=self.text().replace("if: ${{ always() && steps.stage-security-metadata.outcome == 'success' }}","if: ${{ failure() }}")
        self.assertTrue(any('successful metadata staging'in e for _,e in self.errors(text)))
    def test_mutable_action_pin_and_write_permission_reject(self):
        for text in (self.text().replace(APPROVED['actions/checkout']['sha'],'v6'),self.text().replace('contents: read','contents: write')):
            self.assertTrue(self.errors(text))
    def test_named_checkout_must_also_disable_persistence(self):
        text=self.text().replace('      - uses: actions/checkout@','      - name: Checkout\n        uses: actions/checkout@')
        self.assertEqual(self.errors(text),[])
        self.assertTrue(self.errors(text.replace('persist-credentials: false','persist-credentials: true')))
    def test_privileged_triggers_reject(self):
        for trigger in ('pull_request_target','workflow_run'):
            self.assertTrue(self.errors(self.text().replace('  pull_request:', '  '+trigger+':')))
    def test_r_guard_only_reports_a_boolean_and_has_no_vanilla(self):
        self.assertIn('all(empty)',m.CREDENTIAL_GUARD);self.assertNotIn('print(Sys.getenv',m.CREDENTIAL_GUARD)
        self.assertNotIn('R_PROFILE_USER',m.CREDENTIAL_GUARD)

if __name__=='__main__':unittest.main(verbosity=2)
